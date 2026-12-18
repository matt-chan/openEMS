/*
*	Copyright (C) 2026 the openEMS contributors
*
*	This program is free software: you can redistribute it and/or modify
*	it under the terms of the GNU General Public License as published by
*	the Free Software Foundation, either version 3 of the License, or
*	(at your option) any later version.
*
*	This program is distributed in the hope that it will be useful,
*	but WITHOUT ANY WARRANTY; without even the implied warranty of
*	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*	GNU General Public License for more details.
*
*	You should have received a copy of the GNU General Public License
*	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "operator_ext_conformalsheet.h"
#include "engine_ext_conformalsheet.h"
#include "FDTD/operator.h"
#include "FDTD/operator_coeffs.h"
#include "tools/global.h"

#include "ContinuousStructure.h"
#include "CSPropConductingSheet.h"
#include "CSPrimPolyhedron.h"

#include <cmath>
#include <cstdlib>
#include <string>
#include <algorithm>
#include <set>
#include <array>
#include <map>
#include <tuple>
#include <random>

static double EnvDouble(const char* name, double def)
{
	const char* v = std::getenv(name);
	return (v && *v) ? std::atof(v) : def;
}

bool Operator_Ext_ConformalSheet::IsConformalSheet(CSProperties* prop)
{
	if ((prop==NULL) || ((prop->GetType() & CSProperties::CONDUCTINGSHEET)==0))
		return false;
	return prop->ExistAttribute("Conformal") && (std::atof(prop->GetAttributeValue("Conformal").c_str())!=0);
}

bool Operator_Ext_ConformalSheet::HasConformalSheet(ContinuousStructure* CSX)
{
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
		if (IsConformalSheet(prop))
			return true;
	return false;
}

Operator_Ext_ConformalSheet::Operator_Ext_ConformalSheet(Operator* op, double freq) : Operator_Extension(op)
{
	m_Freq = freq;
	m_EMin = EnvDouble("OPENEMS_CONFORMAL_EMIN", m_EMin);
	m_AMin = EnvDouble("OPENEMS_CONFORMAL_AMIN", m_AMin);
	ContinuousStructure* CSX = op->CSX;
	std::vector<CSPrimitives*> taken;
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
	{
		if (!IsConformalSheet(prop))
			continue;
		double Rs = 0;
		if (CSPropConductingSheet* cs = dynamic_cast<CSPropConductingSheet*>(prop))
		{
			const double sigma = cs->GetConductivity(), thick = cs->GetThickness();
			if ((sigma>0) && (freq>0))
			{
				const double delta = 1/std::sqrt(M_PI*freq*4e-7*M_PI*sigma);
				Rs = 1/(sigma*((thick>0) ? std::min(delta, thick) : delta));
			}
		}
		for (size_t i=0; i<prop->GetQtyPrimitives(); ++i)
		{
			CSPrimitives* prim = prop->GetPrimitive(i);
			CSPrimPolyhedron* poly = dynamic_cast<CSPrimPolyhedron*>(prim);
			if (poly==NULL)
			{
				std::cerr << "Operator_Ext_ConformalSheet: a conformal sheet must be drawn as a polyhedron (triangles), primitive " << prim->GetID() << " ignored" << std::endl;
				continue;
			}
			CSTransform* tr = prim->GetTransform();
			if (tr && !tr->HasTransform())
				tr = NULL;
			for (unsigned int f=0; f<poly->GetNumFaces(); ++f)
			{
				unsigned int nv = 0;
				int* v = poly->GetFace(f, nv);
				for (unsigned int k=1; k+1<nv; ++k)   // a fan of triangles
				{
					Tri t;
					const int idx[3] = {v[0], v[k], v[k+1]};
					for (int a=0; a<3; ++a)
					{
						const double* p = poly->GetVertex(idx[a]);
						if (tr)
							tr->Transform(p, t.p[a]);
						else
							for (int d=0; d<3; ++d)
								t.p[a][d] = p[d];
					}
					double e1[3], e2[3];
					for (int d=0; d<3; ++d)
					{
						e1[d] = t.p[1][d]-t.p[0][d];
						e2[d] = t.p[2][d]-t.p[0][d];
					}
					t.nrm[0] = e1[1]*e2[2]-e1[2]*e2[1];
					t.nrm[1] = e1[2]*e2[0]-e1[0]*e2[2];
					t.nrm[2] = e1[0]*e2[1]-e1[1]*e2[0];
					const double len = std::sqrt(t.nrm[0]*t.nrm[0]+t.nrm[1]*t.nrm[1]+t.nrm[2]*t.nrm[2]);
					if (len==0)
						continue;
					for (int d=0; d<3; ++d)
					{
						t.nrm[d] /= len;
						t.bb[2*d] = std::min({t.p[0][d], t.p[1][d], t.p[2][d]});
						t.bb[2*d+1] = std::max({t.p[0][d], t.p[1][d], t.p[2][d]});
					}
					t.Rs = Rs;
					m_Tri.push_back(t);
				}
			}
			taken.push_back(prim);
		}
	}
	// no other part of openEMS sees them (an open polyhedron is not a volume)
	for (CSPrimitives* prim : taken)
		CSX->DeletePrimitive(prim);
}

Operator_Ext_ConformalSheet::Operator_Ext_ConformalSheet(Operator* op, const Operator_Ext_ConformalSheet* other) : Operator_Extension(op)
{
	m_Freq = other->m_Freq;
	m_EMin = other->m_EMin;
	m_AMin = other->m_AMin;
	m_Tri = other->m_Tri;
}

uint64_t Operator_Ext_ConformalSheet::Key(int n, const unsigned int pos[3]) const
{
	const unsigned int* N = m_Op->numLines;
	return (uint64_t)n*N[0]*N[1]*N[2] + ((uint64_t)pos[0]*N[1] + pos[1])*N[2] + pos[2];
}

void Operator_Ext_ConformalSheet::FromKey(uint64_t key, int& n, unsigned int pos[3]) const
{
	const unsigned int* N = m_Op->numLines;
	const uint64_t nodes = (uint64_t)N[0]*N[1]*N[2];
	n = (int)(key/nodes);
	uint64_t r = key%nodes;
	pos[2] = r%N[2]; r /= N[2];
	pos[1] = r%N[1];
	pos[0] = (unsigned int)(r/N[1]);
}

// segment a + s*(b-a), s in (0,1), through triangle t: s or -1
static double SegTri(const double a[3], const double b[3], const double tp[3][3])
{
	double d[3], e1[3], e2[3], p[3], q[3], s[3];
	for (int k=0; k<3; ++k)
	{
		d[k] = b[k]-a[k];
		e1[k] = tp[1][k]-tp[0][k];
		e2[k] = tp[2][k]-tp[0][k];
	}
	p[0] = d[1]*e2[2]-d[2]*e2[1]; p[1] = d[2]*e2[0]-d[0]*e2[2]; p[2] = d[0]*e2[1]-d[1]*e2[0];
	const double det = e1[0]*p[0]+e1[1]*p[1]+e1[2]*p[2];
	const double scale = std::sqrt((e1[0]*e1[0]+e1[1]*e1[1]+e1[2]*e1[2])*(d[0]*d[0]+d[1]*d[1]+d[2]*d[2])*(e2[0]*e2[0]+e2[1]*e2[1]+e2[2]*e2[2]));
	if (std::fabs(det)<=1e-12*scale)
		return -1;
	for (int k=0; k<3; ++k)
		s[k] = a[k]-tp[0][k];
	const double u = (s[0]*p[0]+s[1]*p[1]+s[2]*p[2])/det;
	if ((u<-1e-12) || (u>1+1e-12))
		return -1;
	q[0] = s[1]*e1[2]-s[2]*e1[1]; q[1] = s[2]*e1[0]-s[0]*e1[2]; q[2] = s[0]*e1[1]-s[1]*e1[0];
	const double v = (d[0]*q[0]+d[1]*q[1]+d[2]*q[2])/det;
	if ((v<-1e-12) || (u+v>1+1e-12))
		return -1;
	const double t = (e2[0]*q[0]+e2[1]*q[1]+e2[2]*q[2])/det;
	return ((t>1e-9) && (t<1-1e-9)) ? t : -1;   // an edge ending on a sheet (on its mesh plane) is not cut; a moved sheet is ~1e-7 of the cell away
}

// whether point m lies on triangle t (in its plane, inside), with the tolerance tol (drawing units)
// the part [lo, hi] of segment a + s*(b-a) within tol of triangle tp (projected on its plane): false if none
static bool Clip(const double a[3], const double b[3], const double tp[3][3], const double nrm[3], double tol, double& lo, double& hi)
{
	const double len = std::sqrt((b[0]-a[0])*(b[0]-a[0])+(b[1]-a[1])*(b[1]-a[1])+(b[2]-a[2])*(b[2]-a[2]));
	for (int e=0; e<3 && lo<hi; ++e)
	{
		const double* P = tp[e];
		const double* Q = tp[(e+1)%3];
		double D[3], in[3];
		for (int d=0; d<3; ++d)
			D[d] = Q[d]-P[d];
		in[0] = nrm[1]*D[2]-nrm[2]*D[1];   // in the plane, toward the triangle
		in[1] = nrm[2]*D[0]-nrm[0]*D[2];
		in[2] = nrm[0]*D[1]-nrm[1]*D[0];
		const double il = std::sqrt(in[0]*in[0]+in[1]*in[1]+in[2]*in[2]);
		double f0 = 0, f1 = 0;
		for (int d=0; d<3; ++d)
		{
			f0 += (a[d]-P[d])*in[d]/il;
			f1 += (b[d]-a[d])*in[d]/il;
		}
		f0 += tol;   // its border is on it
		if (std::fabs(f1)<=1e-12*len)
		{
			if (f0<0)
				return false;
		}
		else if (f1>0)
			lo = std::max(lo, -f0/f1);
		else
			hi = std::min(hi, -f0/f1);
	}
	return hi>lo;
}

bool Operator_Ext_ConformalSheet::FindCuts()
{
	Operator* op = m_Op;
	const unsigned int* N = op->numLines;
	std::vector<double> L[3];
	for (int d=0; d<3; ++d)
		for (unsigned int i=0; i<N[d]; ++i)
			L[d].push_back(op->GetDiscLine(d, i));
	auto cellKey = [&](const unsigned int c[3]) {return ((uint64_t)c[0]*N[1] + c[1])*N[2] + c[2];};

	// every sheet either exactly on a mesh plane or in general position: a triangle in a mesh plane's direction
	// within emin of a cell of one is moved onto it, and with it every vertex as near that plane (sheets that
	// meet it stay joined), and its vertices as near a mesh line in that plane (its border on the line); all
	// other coordinates move by a shift far below the cell (and the precision the
	// geometry is given to), so that no sheet passes exactly through a node, along a line or across the end
	// of an edge
	double hmin = 1e300;
	for (int d=0; d<3; ++d)
		for (unsigned int i=0; i+1<N[d]; ++i)
			hmin = std::min(hmin, L[d][i+1]-L[d][i]);
	const double shift[3] = {0.5377e-6*hmin, 0.7213e-6*hmin, 0.4361e-6*hmin};
	auto nearest = [&](int m, double c, double& h) {
		const auto it = std::lower_bound(L[m].begin(), L[m].end(), c);
		unsigned int i = (unsigned int)(it-L[m].begin());
		if ((i==N[m]) || ((i>0) && (c-L[m][i-1]<L[m][i]-c)))
			--i;
		h = (i+1<N[m]) ? L[m][i+1]-L[m][i] : L[m][i]-L[m][i-1];
		return i;
	};
	std::set<std::pair<int, unsigned int>> planes;
	for (Tri& T : m_Tri)
	{
		T.plane = -1;
		for (int m=0; m<3; ++m)
			if (std::fabs(T.nrm[m])>1-1e-9)
			{
				double h;
				const double c = (T.p[0][m]+T.p[1][m]+T.p[2][m])/3;
				const unsigned int i = nearest(m, c, h);
				if (std::fabs(c-L[m][i])<=m_EMin*h)
				{
					T.plane = m;
					T.line = i;
					planes.insert({m, i});
				}
			}
		m_numSnapped += (T.plane>=0);
	}
	m_numMoved = m_Tri.size()-m_numSnapped;
	for (Tri& T : m_Tri)
	{
		for (int v=0; v<3; ++v)
			for (int d=0; d<3; ++d)
			{
				double h;
				const unsigned int i = nearest(d, T.p[v][d], h);
				// near a plane with a sheet on it; or, for a sheet on a mesh plane, its border near a line in it
				if ((planes.count({d, i}) || (T.plane>=0)) && (std::fabs(T.p[v][d]-L[d][i])<=m_EMin*h))
					T.p[v][d] = L[d][i];
				else
					T.p[v][d] += shift[d];
			}
		for (int d=0; d<3; ++d)
		{
			T.bb[2*d] = std::min({T.p[0][d], T.p[1][d], T.p[2][d]});
			T.bb[2*d+1] = std::max({T.p[0][d], T.p[1][d], T.p[2][d]});
		}
	}
	// the triangles of each cell (by its first node)
	std::unordered_map<uint64_t, std::vector<uint32_t>> bucket;
	for (size_t t=0; t<m_Tri.size(); ++t)
	{
		unsigned int lo[3], hi[3];
		bool out = false;
		for (int d=0; d<3; ++d)
		{
			const double tol = 1e-9*(L[d].back()-L[d].front());
			auto a = std::upper_bound(L[d].begin(), L[d].end(), m_Tri[t].bb[2*d]-tol);
			auto b = std::lower_bound(L[d].begin(), L[d].end(), m_Tri[t].bb[2*d+1]+tol);
			if ((b==L[d].begin()) || (a==L[d].end()))
			{
				out = true;
				break;
			}
			lo[d] = (a==L[d].begin()) ? 0 : (unsigned int)(a-L[d].begin())-1;
			hi[d] = std::min((unsigned int)(b-L[d].begin()), N[d]-1);
		}
		if (out)
			continue;
		unsigned int c[3];
		for (c[0]=lo[0]; c[0]<=hi[0]; ++c[0])
			for (c[1]=lo[1]; c[1]<=hi[1]; ++c[1])
				for (c[2]=lo[2]; c[2]<=hi[2]; ++c[2])
					bucket[cellKey(c)].push_back((uint32_t)t);
	}
	if (bucket.empty())
		return false;

	// edges: each edge of each cell with triangles
	std::set<uint64_t> done;
	for (const auto& b : bucket)
	{
		unsigned int c[3];
		uint64_t r = b.first;
		c[2] = r%N[2]; r /= N[2];
		c[1] = r%N[1];
		c[0] = (unsigned int)(r/N[1]);
		for (int n=0; n<3; ++n)
		{
			const int a1 = (n+1)%3, a2 = (n+2)%3;
			for (int o=0; o<4; ++o)
			{
				unsigned int p[3] = {c[0], c[1], c[2]};
				p[a1] += o&1;
				p[a2] += (o>>1)&1;
				if ((p[0]>=N[0]) || (p[1]>=N[1]) || (p[2]>=N[2]) || (p[n]+1>=N[n]))
					continue;
				const uint64_t k = Key(n, p);
				if (!done.insert(k).second)
					continue;
				// the triangles of the (up to) 4 cells around the edge
				std::vector<uint32_t> tris;
				for (int o2=0; o2<4; ++o2)
				{
					unsigned int q[3] = {p[0], p[1], p[2]};
					if ((o2&1) && (q[a1]==0))
						continue;
					if ((o2&2) && (q[a2]==0))
						continue;
					q[a1] -= o2&1;
					q[a2] -= (o2>>1)&1;
					auto it = bucket.find(cellKey(q));
					if (it!=bucket.end())
						tris.insert(tris.end(), it->second.begin(), it->second.end());
				}
				std::sort(tris.begin(), tris.end());
				tris.erase(std::unique(tris.begin(), tris.end()), tris.end());
				const double A[3] = {L[0][p[0]], L[1][p[1]], L[2][p[2]]};
				double B[3] = {A[0], A[1], A[2]};
				B[n] = L[n][p[n]+1];
				// the sheets the edge lies on: the parts of it on them
				std::vector<std::pair<double, double>> cover;
				// the others: where they cross it
				std::vector<double> ts;
				uint32_t tri = 0, onTri = 0;
				const double len = B[n]-A[n];
				for (uint32_t t : tris)
				{
					const Tri& T = m_Tri[t];
					double dA = 0, dB = 0;
					for (int d=0; d<3; ++d)
					{
						dA += (A[d]-T.p[0][d])*T.nrm[d];
						dB += (B[d]-T.p[0][d])*T.nrm[d];
					}
					if ((std::fabs(dA)<=4e-6*hmin) && (std::fabs(dB)<=4e-6*hmin))   // on it, up to the shift
					{
						double lo = 0, hi = 1;
						if (Clip(A, B, T.p, T.nrm, 1e-9*len, lo, hi))
						{
							cover.push_back({lo, hi});
							onTri = t;
						}
						continue;
					}
					const double x = SegTri(A, B, T.p);
					if (x<0)
						continue;
					bool dup = false;   // through an edge or a corner shared by triangles
					for (double y : ts)
						dup |= std::fabs(x-y)<1e-9;
					if (!dup)
					{
						ts.push_back(x);
						tri = t;
					}
				}
				std::sort(cover.begin(), cover.end());
				std::vector<std::pair<double, double>> merged;
				for (const auto& iv : cover)
					if (merged.empty() || (iv.first>merged.back().second))
						merged.push_back(iv);
					else
						merged.back().second = std::max(merged.back().second, iv.second);
				auto freeIn = [&](double a, double b) {   // the length of [a, b] off the sheets in the line
					double f = b-a;
					for (const auto& iv : merged)
						f -= std::max(0.0, std::min(b, iv.second)-std::max(a, iv.first));
					return f;
				};
				const double fc = 1-freeIn(0, 1);
				if (fc>=1-m_EMin)
				{
					m_PECEdges.push_back(k);
					m_PECTri.push_back(onTri);
				}
				if (ts.empty())
				{
					// only sheets in its line: metal, or its free part keeps C/(free part)
					if ((fc>m_EMin) && (fc<1-m_EMin))
					{
						m_PartEdges[k] = 1-fc;
						m_PartTri[k] = onTri;
					}
					continue;
				}
				// crossed: the part before the first crossing and the one after the last, each C/(its free
				// length), a part under emin metal; between two crossings it is metal (a sheet on both sides)
				std::sort(ts.begin(), ts.end());
				if (ts.size()>1)
					++m_numMulti;
				const double fLo = freeIn(0, ts.front()), fHi = freeIn(ts.back(), 1);
				m_CutEdges[k] = {0.5*(ts.front()+ts.back()), fLo<m_EMin, fHi<m_EMin, tri, fLo, fHi};
			}
		}
	}

	// faces in the plane of a sheet next to a partly covered edge: their free area (the part off the sheet)
	for (const auto& pe : m_PartEdges)
	{
		const Tri& T = m_Tri[m_PartTri[pe.first]];
		int d;
		unsigned int p[3];
		FromKey(pe.first, d, p);
		const double nn = std::sqrt(T.nrm[0]*T.nrm[0]+T.nrm[1]*T.nrm[1]+T.nrm[2]*T.nrm[2]);
		int m = -1;
		for (int a=0; a<3; ++a)
			if (std::fabs(T.nrm[a])>(1-1e-9)*nn)
				m = a;
		if (m<0)
			continue;   // an oblique plane: its faces stay as they are
		const int o = 3-d-m;
		for (int side=0; side<2; ++side)
		{
			unsigned int q[3] = {p[0], p[1], p[2]};
			if (side==1)
			{
				if (q[o]==0)
					continue;
				--q[o];
			}
			if ((q[o]+1>=N[o]) || (q[d]+1>=N[d]))
				continue;
			const uint64_t fk = Key(m, q);
			if (m_PartFaces.count(fk))
				continue;
			// the face's square in (u, v) = (m+1, m+2) and the triangles of the sheet's plane around it
			const int u = (m+1)%3, v = (m+2)%3;
			const double u0 = L[u][q[u]], u1 = L[u][q[u]+1], v0 = L[v][q[v]], v1 = L[v][q[v]+1];
			std::vector<uint32_t> tris;
			for (int c=0; c<2; ++c)
			{
				unsigned int cq[3] = {q[0], q[1], q[2]};
				if (c==1)
				{
					if (cq[m]==0)
						continue;
					--cq[m];
				}
				auto it = bucket.find(cellKey(cq));
				if (it!=bucket.end())
					tris.insert(tris.end(), it->second.begin(), it->second.end());
			}
			std::sort(tris.begin(), tris.end());
			tris.erase(std::unique(tris.begin(), tris.end()), tris.end());
			double covered = 0;
			for (uint32_t t : tris)
			{
				const Tri& S = m_Tri[t];
				if ((S.plane!=m) || (S.line!=q[m]))
					continue;
				// clip the square by the triangle's three half-planes
				std::vector<std::array<double, 2>> poly = {{u0, v0}, {u1, v0}, {u1, v1}, {u0, v1}};
				const double sgn = (S.nrm[m]>0) ? 1 : -1;   // (u, v, m) is right-handed: CCW about +m
				for (int e=0; e<3 && !poly.empty(); ++e)
				{
					const double Pu = S.p[e][u], Pv = S.p[e][v];
					const double Du = S.p[(e+1)%3][u]-Pu, Dv = S.p[(e+1)%3][v]-Pv;
					auto f = [&](const std::array<double, 2>& X) {return sgn*(Du*(X[1]-Pv) - Dv*(X[0]-Pu));};
					std::vector<std::array<double, 2>> out;
					for (size_t i=0; i<poly.size(); ++i)
					{
						const auto& X = poly[i];
						const auto& Y = poly[(i+1)%poly.size()];
						const double fx = f(X), fy = f(Y);
						if (fx>=0)
							out.push_back(X);
						if ((fx>=0)!=(fy>=0))
						{
							const double w = fx/(fx-fy);
							out.push_back({X[0]+w*(Y[0]-X[0]), X[1]+w*(Y[1]-X[1])});
						}
					}
					poly.swap(out);
				}
				double ar = 0;
				for (size_t i=0; i<poly.size(); ++i)
					ar += poly[i][0]*poly[(i+1)%poly.size()][1] - poly[(i+1)%poly.size()][0]*poly[i][1];
				covered += std::fabs(0.5*ar);
			}
			const double freeA = 1 - covered/((u1-u0)*(v1-v0));
			if ((freeA<1-1e-6) && (freeA>1e-6))
				m_PartFaces[fk] = freeA;
		}
	}

	// faces: split if exactly two of their edges are cut, by the line between the crossings
	done.clear();
	for (const auto& b : bucket)
	{
		unsigned int c[3];
		uint64_t r = b.first;
		c[2] = r%N[2]; r /= N[2];
		c[1] = r%N[1];
		c[0] = (unsigned int)(r/N[1]);
		for (int n=0; n<3; ++n)
			for (int up=0; up<2; ++up)
			{
				const int nP = (n+1)%3, nPP = (n+2)%3;
				unsigned int p[3] = {c[0], c[1], c[2]};
				p[n] += up;
				if ((p[n]>=N[n]) || (p[nP]+1>=N[nP]) || (p[nPP]+1>=N[nPP]))
					continue;
				const uint64_t k = Key(n, p);
				if (!done.insert(k).second)
					continue;
				// the loop: left (nPP at c0, to c2), right (nPP at c1, to c3), bottom (nP at c0, to c1), top (nP at c2, to c3)
				unsigned int q[3];
				const double du = L[nP][p[nP]+1]-L[nP][p[nP]], dv = L[nPP][p[nPP]+1]-L[nPP][p[nPP]];
				double X[2][2];
				int nx = 0;
				double Rs = 0, nrm[3] = {0, 0, 0};
				auto cut = [&](int d, int s1, int s2, double& t) {
					q[0] = p[0]; q[1] = p[1]; q[2] = p[2];
					q[nP] += s1; q[nPP] += s2;
					auto it = m_CutEdges.find(Key(d, q));
					if (it==m_CutEdges.end())
						return false;
					t = it->second.t;
					return true;
				};
				auto triOf = [&](int d, int s1, int s2) {
					q[0] = p[0]; q[1] = p[1]; q[2] = p[2];
					q[nP] += s1; q[nPP] += s2;
					auto it = m_CutEdges.find(Key(d, q));
					if (it==m_CutEdges.end())
						return;
					const Tri& T = m_Tri[it->second.tri];
					Rs += 0.5*T.Rs;
					const double sg = (nrm[0]*T.nrm[0]+nrm[1]*T.nrm[1]+nrm[2]*T.nrm[2]<0) ? -1 : 1;
					for (int a=0; a<3; ++a)
						nrm[a] += sg*T.nrm[a];
				};
				double t;
				int cuts = 0;
				if (cut(nPP, 0, 0, t)) {++cuts; if (nx<2) {X[nx][0] = 0; X[nx][1] = t*dv;} ++nx;}
				if (cut(nPP, 1, 0, t)) {++cuts; if (nx<2) {X[nx][0] = du; X[nx][1] = t*dv;} ++nx;}
				if (cut(nP, 0, 0, t)) {++cuts; if (nx<2) {X[nx][0] = t*du; X[nx][1] = 0;} ++nx;}
				if (cut(nP, 0, 1, t)) {++cuts; if (nx<2) {X[nx][0] = t*du; X[nx][1] = dv;} ++nx;}
				if (cuts!=2)
					continue;   // none; or the sheet ends inside (one: the loop goes round its border); or several sheets
				const double C[4][2] = {{0, 0}, {du, 0}, {0, dv}, {du, dv}};
				double s[4];
				bool degenerate = false;
				for (int i=0; i<4; ++i)
				{
					s[i] = (X[1][0]-X[0][0])*(C[i][1]-X[0][1]) - (X[1][1]-X[0][1])*(C[i][0]-X[0][0]);
					degenerate |= std::fabs(s[i])<=1e-12*du*dv;
				}
				if (degenerate)
					continue;
				Split sp;
				for (int i=0; i<4; ++i)
					sp.inA[i] = (s[i]>0)==(s[0]>0);
				// the cut edges are exactly those with ends in different parts
				auto differ = [&](int a, int bb) {return sp.inA[a]!=sp.inA[bb];};
				const bool ok = (differ(0, 2)==cut(nPP, 0, 0, t)) && (differ(1, 3)==cut(nPP, 1, 0, t)) &&
								(differ(0, 1)==cut(nP, 0, 0, t)) && (differ(2, 3)==cut(nP, 0, 1, t));
				if (!ok)
					continue;
				// the area of part A: the square c0 c1 c3 c2 clipped to the side of c0
				const int ring[4] = {0, 1, 3, 2};
				std::vector<std::array<double, 2>> poly;
				for (int i=0; i<4; ++i)
				{
					const int a = ring[i], bb = ring[(i+1)%4];
					if (sp.inA[a])
						poly.push_back({C[a][0], C[a][1]});
					if (differ(a, bb))
					{
						const double w = s[a]/(s[a]-s[bb]);
						poly.push_back({C[a][0]+w*(C[bb][0]-C[a][0]), C[a][1]+w*(C[bb][1]-C[a][1])});
					}
				}
				double area = 0;
				for (size_t i=0; i<poly.size(); ++i)
				{
					const auto& P = poly[i];
					const auto& Q = poly[(i+1)%poly.size()];
					area += P[0]*Q[1]-Q[0]*P[1];
				}
				area = std::fabs(0.5*area)/(du*dv);
				sp.area[0] = area;
				sp.area[1] = 1-area;
				// the sheet's piece of the loop: E along it is Rs times the surface current, n_sheet x H; of H along n
				// (the current of this face) the part along the chord's in-sheet normal
				triOf(nPP, 0, 0); triOf(nPP, 1, 0); triOf(nP, 0, 0); triOf(nP, 0, 1);
				sp.Rloss = 0;
				if (Rs>0)
				{
					double ch[3] = {0, 0, 0};
					ch[nP] = X[1][0]-X[0][0];
					ch[nPP] = X[1][1]-X[0][1];
					const double len = std::sqrt(ch[nP]*ch[nP] + ch[nPP]*ch[nPP]);
					const double nn = std::max(std::sqrt(nrm[0]*nrm[0]+nrm[1]*nrm[1]+nrm[2]*nrm[2]), 1e-300);
					// t = chord x n_sheet / |chord|, in the sheet across the chord. At the sheet H is tangential and
					// the chord lies in the face, so the current of the face, H.e_n, is H.t t_n: the EMF along the
					// chord, Rs*(n_sheet x H).chord = Rs*len*H.t, is Rs*len*H_n/t_n
					const double cx = std::max(std::fabs((ch[(n+1)%3]*nrm[(n+2)%3] - ch[(n+2)%3]*nrm[(n+1)%3])/(len*nn)), 0.2);
					// the dual length along n
					const double d0 = (p[n]>0) ? L[n][p[n]]-L[n][p[n]-1] : L[n][p[n]+1]-L[n][p[n]];
					const double d1 = (p[n]+1<N[n]) ? L[n][p[n]+1]-L[n][p[n]] : d0;
					sp.Rloss = Rs*len/(cx*0.5*(d0+d1));
				}
				m_SplitFaces[k] = sp;
			}
	}

	// the loss of a sheet on the grid lines: a face with an edge on it has the sheet in its loop, the
	// EMF along the edge Rs*len*H.t with t = e_d x n_sheet, as for a chord above
	for (size_t i=0; i<m_PECEdges.size(); ++i)
	{
		const Tri& T = m_Tri[m_PECTri[i]];
		if (T.Rs<=0)
			continue;
		int d;
		unsigned int p[3];
		FromKey(m_PECEdges[i], d, p);
		const double nn = std::sqrt(T.nrm[0]*T.nrm[0]+T.nrm[1]*T.nrm[1]+T.nrm[2]*T.nrm[2]);
		const double len = L[d][p[d]+1]-L[d][p[d]];
		for (int n=0; n<3; ++n)
		{
			if (n==d)
				continue;
			const int m = 3-d-n;
			// (e_d x n_sheet)_n = +-n_sheet_m
			const double tn = std::fabs(T.nrm[m])/nn;
			if (tn<0.2)
				continue;   // the sheet is (nearly) in the plane of these faces
			const double d0 = (p[n]>0) ? L[n][p[n]]-L[n][p[n]-1] : L[n][p[n]+1]-L[n][p[n]];
			const double d1 = (p[n]+1<N[n]) ? L[n][p[n]+1]-L[n][p[n]] : d0;
			const double R = T.Rs*len/(tn*0.5*(d0+d1));
			for (int side=0; side<2; ++side)
			{
				unsigned int q[3] = {p[0], p[1], p[2]};
				if (side==1)
				{
					if (q[m]==0)
						continue;
					--q[m];
				}
				if ((q[m]+1>=N[m]) || (q[d]+1>=N[d]))
					continue;
				m_EdgeLoss[Key(n, q)] += R;
			}
		}
	}
	if (EnvDouble("OPENEMS_SHEET_BORDER", 3)>0)
		BorderFactors(L);
	return !m_CutEdges.empty() || !m_PECEdges.empty() || !m_PartEdges.empty() || !m_EdgeK.empty() || !m_FaceK.empty();
}

/* The field at a sheet's free border, for the edges and faces near it. Next to the border of a thin
   conductor the field is that of a half-plane, singular as 1/sqrt(r): in the plane across the border,
   with u outward along the sheet and v along its normal, phi = Re sqrt(u+iv) (zero on the sheet) and the
   magnetic potential psi = Im sqrt(u+iv) (H normal to the sheet zero on it). The update of an edge
   takes its field as uniform; with this field its C is right times
       K = len^2 * int E.t^2 dV / (V^2 * Vol),   V = int E.t dl along it,
   over its cell (the edge and the dual face around it), the energy kept: Classen et al., Enhanced FDTD
   edge correction (2010), for any position of the border in the cell. A face's L likewise, with H
   along its dual edge. For the edges and faces within a cell and a half of a border on a mesh plane,
   each by the border nearest; the border's own direction, its field regular, is left alone. */
static void HalfPlaneField(double u, double v, double& Eu, double& Ev, double& Hu, double& Hv)
{
	// sqrt with the cut along the sheet (u<0, v=0): arg in (-pi, pi]
	const double r = std::sqrt(u*u+v*v);
	if (r<=0)
	{
		Eu = Ev = Hu = Hv = 0;
		return;
	}
	const double th = std::atan2(v, u), sr = std::sqrt(r);
	// d/dz sqrt(z) = 1/(2 sqrt z) = exp(-i th/2)/(2 sqrt r); E = -grad Re sqrt: (Eu, Ev) = -(Re f', -Im f')
	const double re = std::cos(0.5*th)/(2*sr), im = -std::sin(0.5*th)/(2*sr);
	Eu = -re;
	Ev = im;
	// H = -grad Im sqrt: (Hu, Hv) = -(Im f', Re f')
	Hu = -im;
	Hv = -re;
}

void Operator_Ext_ConformalSheet::BorderFactors(const std::vector<double>* L)
{
	const unsigned int* N = m_Op->numLines;
	double hmin = 1e300;
	for (int d=0; d<3; ++d)
		for (unsigned int i=0; i+1<N[d]; ++i)
			hmin = std::min(hmin, L[d][i+1]-L[d][i]);
	const double q = 1e-5*hmin;
	auto vk = [&](const double* v) {
		return std::make_tuple(std::llround(v[0]/q), std::llround(v[1]/q), std::llround(v[2]/q));
	};
	typedef std::tuple<long long, long long, long long> VK;
	// the triangle edges of each mesh plane's sheets, and how many triangles (of any sheet) share each
	std::map<std::pair<VK, VK>, int> uses;
	for (const Tri& T : m_Tri)
		for (int e=0; e<3; ++e)
		{
			VK a = vk(T.p[e]), b = vk(T.p[(e+1)%3]);
			if (b<a)
				std::swap(a, b);
			++uses[{a, b}];
		}
	struct Border {double p0[3], p1[3], w[3], u[3], v[3], len;};
	std::vector<Border> borders;
	for (const Tri& T : m_Tri)
	{
		if (T.plane<0)
			continue;
		for (int e=0; e<3; ++e)
		{
			const double* A = T.p[e];
			const double* B = T.p[(e+1)%3];
			const double* C = T.p[(e+2)%3];
			VK a = vk(A), b = vk(B);
			if (b<a)
				std::swap(a, b);
			if (uses[{a, b}]!=1)
				continue;   // shared: inside a sheet, or where two sheets meet
			Border bd;
			double len = 0;
			for (int d=0; d<3; ++d)
			{
				bd.p0[d] = A[d];
				bd.p1[d] = B[d];
				bd.w[d] = B[d]-A[d];
				len += bd.w[d]*bd.w[d];
				bd.v[d] = (d==T.plane) ? 1 : 0;
			}
			len = std::sqrt(len);
			if (len<=q)
				continue;
			for (int d=0; d<3; ++d)
				bd.w[d] /= len;
			bd.len = len;
			// u = w x v, turned to point away from the triangle
			bd.u[0] = bd.w[1]*bd.v[2]-bd.w[2]*bd.v[1];
			bd.u[1] = bd.w[2]*bd.v[0]-bd.w[0]*bd.v[2];
			bd.u[2] = bd.w[0]*bd.v[1]-bd.w[1]*bd.v[0];
			double s = 0;
			for (int d=0; d<3; ++d)
				s += (C[d]-A[d])*bd.u[d];
			if (s>0)
				for (int d=0; d<3; ++d)
					bd.u[d] = -bd.u[d];
			borders.push_back(bd);
		}
	}
	if (borders.empty())
		return;

	// local coordinates of a point: (u, v) across the border, and how far along it is past its ends
	auto local = [&](const Border& b, const double* x, double& u, double& v, double& off) {
		double r[3], a = 0;
		for (int d=0; d<3; ++d)
			r[d] = x[d]-b.p0[d];
		u = v = 0;
		for (int d=0; d<3; ++d)
		{
			u += r[d]*b.u[d];
			v += r[d]*b.v[d];
			a += r[d]*b.w[d];
		}
		off = std::max(0.0, std::max(-a, a-b.len));
	};
	// 3D Gauss over a box, each axis in pieces graded toward both ends (a singular line may cross it anywhere)
	static const double gx[6] = {-0.9324695142, -0.6612093865, -0.2386191861, 0.2386191861, 0.6612093865, 0.9324695142};
	static const double gw[6] = {0.1713244924, 0.3607615730, 0.4679139346, 0.4679139346, 0.3607615730, 0.1713244924};
	const int NP = 6;   // pieces per axis
	auto nodes1 = [&](double a, double b, std::vector<double>& x, std::vector<double>& w) {
		x.clear();
		w.clear();
		for (int k=0; k<NP; ++k)
		{
			const double lo = a+(b-a)*k/NP, hi = a+(b-a)*(k+1)/NP;
			for (int g=0; g<6; ++g)
			{
				x.push_back(0.5*(lo+hi)+0.5*(hi-lo)*gx[g]);
				w.push_back(0.5*(hi-lo)*gw[g]);
			}
		}
	};
	// the dual interval of line i on axis a
	auto dual = [&](int a, unsigned int i, double& lo, double& hi) {
		lo = (i>0) ? 0.5*(L[a][i-1]+L[a][i]) : L[a][i];
		hi = (i+1<N[a]) ? 0.5*(L[a][i]+L[a][i+1]) : L[a][i];
	};
	std::set<uint64_t> pec(m_PECEdges.begin(), m_PECEdges.end());
	// lumped elements and excitations keep their edges as they are (their own coefficients)
	std::vector<std::array<double, 6>> keep;
	for (CSProperties* prop : m_Op->CSX->GetPropertyByType((CSProperties::PropertyType)(CSProperties::LUMPED_ELEMENT | CSProperties::EXCITATION)))
		for (size_t i=0; i<prop->GetQtyPrimitives(); ++i)
		{
			std::array<double, 6> bb;
			if (prop->GetPrimitive(i)->GetBoundBox(bb.data()))
			{
				for (int a=0; a<3; ++a)
					if (bb[2*a]>bb[2*a+1])
						std::swap(bb[2*a], bb[2*a+1]);
				keep.push_back(bb);
			}
		}
	auto kept = [&](const double* x) {
		for (const auto& bb : keep)
		{
			bool in = true;
			for (int a=0; a<3; ++a)
				in &= (x[a]>=bb[2*a]-q) && (x[a]<=bb[2*a+1]+q);
			if (in)
				return true;
		}
		return false;
	};
	// one element: E (mag false) along an edge of axis d, or H along the dual edge of the face of normal d
	auto factor = [&](const Border& b, bool mag, int d, const double box[3][2], const double* A, double lenA) {
		std::vector<double> X[3], W[3];
		for (int a=0; a<3; ++a)
			nodes1(box[a][0], box[a][1], X[a], W[a]);
		const double td[3] = {b.u[d], b.v[d], b.w[d]};   // the element's direction in (u, v, w)
		double energy = 0, vol = 0;
		double P[3];
		for (size_t i=0; i<X[0].size(); ++i)
			for (size_t j=0; j<X[1].size(); ++j)
				for (size_t k=0; k<X[2].size(); ++k)
				{
					P[0] = X[0][i];
					P[1] = X[1][j];
					P[2] = X[2][k];
					double u, v, off;
					local(b, P, u, v, off);
					double Eu, Ev, Hu, Hv;
					HalfPlaneField(u, v, Eu, Ev, Hu, Hv);
					const double f = mag ? (Hu*td[0]+Hv*td[1]) : (Eu*td[0]+Ev*td[1]);
					const double wt = W[0][i]*W[1][j]*W[2][k];
					energy += wt*f*f;
					vol += wt;
				}
		// along the element: its line integral (the potential is not single valued across the sheet)
		std::vector<double> x, w;
		nodes1(0, lenA, x, w);
		double V = 0;
		for (size_t i=0; i<x.size(); ++i)
		{
			for (int a=0; a<3; ++a)
				P[a] = A[a];
			P[d] += x[i];
			double u, v, off;
			local(b, P, u, v, off);
			double Eu, Ev, Hu, Hv;
			HalfPlaneField(u, v, Eu, Ev, Hu, Hv);
			V += w[i]*(mag ? (Hu*td[0]+Hv*td[1]) : (Eu*td[0]+Ev*td[1]));
		}
		if (std::fabs(V)<=1e-9)
			return 1.0;
		return lenA*lenA*energy/(V*V*vol);
	};

	// the elements near each border: within a cell and a half across it, by the border nearest
	std::unordered_map<uint64_t, std::pair<double, size_t>> bestE, bestF;
	for (size_t bi=0; bi<borders.size(); ++bi)
	{
		const Border& b = borders[bi];
		unsigned int lo[3], hi[3];
		for (int a=0; a<3; ++a)
		{
			const double m0 = std::min(b.p0[a], b.p1[a]), m1 = std::max(b.p0[a], b.p1[a]);
			auto i0 = std::lower_bound(L[a].begin(), L[a].end(), m0);
			auto i1 = std::upper_bound(L[a].begin(), L[a].end(), m1);
			lo[a] = (unsigned int)std::max<long>(0, (long)(i0-L[a].begin())-2);
			hi[a] = (unsigned int)std::min<long>(N[a]-1, (long)(i1-L[a].begin())+1);
		}
		unsigned int p[3];
		for (p[0]=lo[0]; p[0]<=hi[0]; ++p[0])
			for (p[1]=lo[1]; p[1]<=hi[1]; ++p[1])
				for (p[2]=lo[2]; p[2]<=hi[2]; ++p[2])
					for (int d=0; d<3; ++d)
					{
						if (std::fabs(b.w[d])>0.99)
							continue;   // along the border
						if (p[d]+1>=N[d])
							continue;
						// edge (d, p): its middle; face (d, p): its centre
						for (int mag=0; mag<2; ++mag)
						{
							double M[3], h = 0;
							for (int a=0; a<3; ++a)
							{
								const bool half = mag ? (a!=d) : (a==d);
								M[a] = half ? 0.5*(L[a][p[a]]+L[a][std::min(p[a]+1, N[a]-1)]) : L[a][p[a]];
								h = std::max(h, L[a][std::min(p[a]+1, N[a]-1)]-L[a][p[a]]);
							}
							double u, v, off;
							local(b, M, u, v, off);
							const double dist = std::sqrt(u*u+v*v+off*off);
							if (dist>1.5*h)
								continue;
							auto& best = mag ? bestF : bestE;
							const uint64_t k = Key(d, p);
							auto it = best.find(k);
							if ((it==best.end()) || (dist<it->second.first))
								best[k] = {dist, bi};
						}
					}
	}
	const int which = (int)EnvDouble("OPENEMS_SHEET_BORDER", 3);
	if (!(which&1))
		bestE.clear();
	if (!(which&2))
		bestF.clear();
	for (const auto& e : bestE)
	{
		int d;
		unsigned int p[3];
		FromKey(e.first, d, p);
		if (pec.count(e.first) || m_CutEdges.count(e.first))
			continue;
		double mid[3];
		for (int a=0; a<3; ++a)
			mid[a] = (a==d) ? 0.5*(L[a][p[a]]+L[a][p[a]+1]) : L[a][p[a]];
		if (kept(mid))
			continue;
		double box[3][2], A[3];
		for (int a=0; a<3; ++a)
		{
			A[a] = L[a][p[a]];
			if (a==d)
			{
				box[a][0] = L[a][p[a]];
				box[a][1] = L[a][p[a]+1];
			}
			else
				dual(a, p[a], box[a][0], box[a][1]);
		}
		const double K = factor(borders[e.second.second], false, d, box, A, L[d][p[d]+1]-L[d][p[d]]);
		if (std::isfinite(K) && (K>0))
			m_EdgeK[e.first] = std::min(20.0, std::max(0.05, K));
	}
	for (const auto& f : bestF)
	{
		int d;
		unsigned int p[3];
		FromKey(f.first, d, p);
		if (m_SplitFaces.count(f.first))
			continue;
		bool ok = true;
		double box[3][2], A[3];
		for (int a=0; a<3; ++a)
			if (a==d)
			{
				dual(a, p[a], box[a][0], box[a][1]);
				A[a] = box[a][0];
			}
			else
			{
				if (p[a]+1>=N[a])
					ok = false;
				else
				{
					box[a][0] = L[a][p[a]];
					box[a][1] = L[a][p[a]+1];
					A[a] = 0.5*(box[a][0]+box[a][1]);
				}
			}
		if (!ok || (box[d][1]<=box[d][0]))
			continue;
		const double K = factor(borders[f.second.second], true, d, box, A, box[d][1]-box[d][0]);
		if (std::isfinite(K) && (K>0))
			m_FaceK[f.first] = std::min(20.0, std::max(0.05, K));
	}
	m_numBorder = borders.size();
	if (getenv("OPENEMS_SHEET_DEBUG"))
	{
		for (const auto& e : m_EdgeK)
		{
			int d; unsigned int p[3];
			FromKey(e.first, d, p);
			std::cerr << "edgeK " << d << " " << L[0][p[0]] << " " << L[1][p[1]] << " " << L[2][p[2]] << " " << e.second << std::endl;
		}
		for (const auto& e : m_FaceK)
		{
			int d; unsigned int p[3];
			FromKey(e.first, d, p);
			std::cerr << "faceK " << d << " " << L[0][p[0]] << " " << L[1][p[1]] << " " << L[2][p[2]] << " " << e.second << std::endl;
		}
	}
}

void Operator_Ext_ConformalSheet::BuildUnknowns()
{
	Operator* op = m_Op;
	const unsigned int* N = op->numLines;
	auto engine = [](int n, const unsigned int p[3]) {Ref r; r.ghost = -1; r.n = (uint8_t)n; r.pos[0] = p[0]; r.pos[1] = p[1]; r.pos[2] = p[2]; return r;};
	auto ghost = [](int32_t g, int n, const unsigned int p[3]) {Ref r; r.ghost = g; r.n = (uint8_t)n; r.pos[0] = p[0]; r.pos[1] = p[1]; r.pos[2] = p[2]; return r;};

	// the voltage unknowns of the cut edges: lo part in the engine, hi part a ghost
	std::unordered_map<uint64_t, int32_t> hiGhost;
	std::unordered_map<uint64_t, size_t> voltOf;   // engine edge key -> its unknown
	std::unordered_map<uint64_t, size_t> ghostVoltOf;
	for (const auto& ce : m_CutEdges)
	{
		int n;
		unsigned int p[3];
		FromKey(ce.first, n, p);
		FDTD_FLOAT C, G;
		op->GetECPair(0, n, p, C, G);
		const double t = ce.second.t;
		if (!ce.second.pecLo)
		{
			voltOf[ce.first] = m_Volt.size();
			m_Volt.push_back({engine(n, p), 0, 0, C/ce.second.fLo, G/ce.second.fLo, {}});
		}
		else
			++m_numPECParts;
		if (!ce.second.pecHi)
		{
			const int32_t g = (int32_t)m_numGhost[0]++;
			hiGhost[ce.first] = g;
			ghostVoltOf[ce.first] = m_Volt.size();
			m_Volt.push_back({ghost(g, n, p), 0, 0, C/ce.second.fHi, G/ce.second.fHi, {}});
		}
		else
			++m_numPECParts;
	}

	// the faces: split (two parts) or touched (one, both parts of its cut edges)
	struct LoopEdge {int d; int s1, s2; int cs, ce; int8_t sign;};
	auto loopOf = [](int n, LoopEdge le[4]) {
		const int nP = (n+1)%3, nPP = (n+2)%3;
		le[0] = {nPP, 0, 0, 0, 2, +1};   // left:   +V(nPP, p)
		le[1] = {nPP, 1, 0, 1, 3, -1};   // right:  -V(nPP, p+nP)
		le[2] = {nP, 0, 0, 0, 1, -1};    // bottom: -V(nP, p)
		le[3] = {nP, 0, 1, 2, 3, +1};    // top:    +V(nP, p+nPP)
	};
	std::set<uint64_t> faces;
	for (const auto& sf : m_SplitFaces)
		faces.insert(sf.first);
	// faces with a cut edge: the 4 around each
	for (const auto& ce : m_CutEdges)
	{
		int n;
		unsigned int p[3];
		FromKey(ce.first, n, p);
		const int nP = (n+1)%3, nPP = (n+2)%3;
		// the faces containing edge n at p: (nPP, p), (nPP, p-nP), (nP, p), (nP, p-nPP)
		for (int k=0; k<4; ++k)
		{
			unsigned int q[3] = {p[0], p[1], p[2]};
			const int f = (k<2) ? nPP : nP;
			const int back = (k<2) ? nP : nPP;
			if (k&1)
			{
				if (q[back]==0)
					continue;
				--q[back];
			}
			const int fP = (f+1)%3, fPP = (f+2)%3;
			if ((q[fP]+1>=N[fP]) || (q[fPP]+1>=N[fPP]))
				continue;
			faces.insert(Key(f, q));
		}
	}
	for (const auto& pf : m_PartFaces)
		if (!m_SplitFaces.count(pf.first))
			faces.insert(pf.first);
	for (const auto& fk : m_FaceK)
		if (!m_SplitFaces.count(fk.first))
			faces.insert(fk.first);
	std::unordered_map<uint64_t, size_t> currOf, ghostCurrOf;
	std::set<uint64_t> affectedEdges;
	for (const auto& ce : m_CutEdges)
		affectedEdges.insert(ce.first);
	for (const auto& pe : m_PartEdges)
		if (!m_CutEdges.count(pe.first))
			affectedEdges.insert(pe.first);
	for (const auto& ek : m_EdgeK)
		affectedEdges.insert(ek.first);
	for (uint64_t fk : faces)
	{
		int n;
		unsigned int p[3];
		FromKey(fk, n, p);
		const int nP = (n+1)%3, nPP = (n+2)%3;
		LoopEdge le[4];
		loopOf(n, le);
		FDTD_FLOAT Lv, Rv;
		op->GetECPair(1, n, p, Lv, Rv);
		auto sf = m_SplitFaces.find(fk);
		const int parts = (sf==m_SplitFaces.end()) ? 1 : 2;
		for (int part=0; part<parts; ++part)
		{
			Unknown u;
			if (parts==1)
			{
				u.at = engine(n, p);
				u.ec0 = Lv;
				u.ec1 = Rv;
				auto pf = m_PartFaces.find(fk);
				auto fK = m_FaceK.find(fk);
				if (fK!=m_FaceK.end())
				{
					// near a sheet's border (on it too, partly): the field there
					u.ec0 = Lv*fK->second;
					u.ec1 = Rv*fK->second;
				}
				else if (pf!=m_PartFaces.end())
				{
					// in a sheet's plane, partly on it: H normal to the sheet only in the free part
					double a = pf->second;
					if (a<m_AMin)
					{
						a = m_AMin;
						++m_numClamped;
					}
					u.ec0 = Lv*a;
					u.ec1 = Rv*a;
				}
				auto el = m_EdgeLoss.find(fk);
				if (el!=m_EdgeLoss.end())
				{
					u.ec1 += el->second;
					m_EdgeLoss.erase(el);   // done here; the rest are the engine's
				}
			}
			else
			{
				double a = sf->second.area[part];
				if (a<m_AMin)
				{
					a = m_AMin;
					++m_numClamped;
				}
				u.at = (part==0) ? engine(n, p) : ghost((int32_t)m_numGhost[1]++, n, p);
				u.ec0 = Lv*a;
				u.ec1 = Rv*a + sf->second.Rloss;
			}
			for (int i=0; i<4; ++i)
			{
				unsigned int q[3] = {p[0], p[1], p[2]};
				q[nP] += le[i].s1;
				q[nPP] += le[i].s2;
				const uint64_t ek = Key(le[i].d, q);
				if (parts==2)
					affectedEdges.insert(ek);
				auto c = m_CutEdges.find(ek);
				if (c==m_CutEdges.end())
				{
					// uncut: in this part if its first corner is
					if ((parts==1) || ((sf->second.inA[le[i].cs]!=0)==(part==0)))
						u.row.push_back({engine(le[i].d, q), le[i].sign});
					continue;
				}
				const bool lo = (parts==1) || ((sf->second.inA[le[i].cs]!=0)==(part==0));
				const bool hi = (parts==1) || ((sf->second.inA[le[i].ce]!=0)==(part==0));
				if (lo && !c->second.pecLo)
					u.row.push_back({engine(le[i].d, q), le[i].sign});
				if (hi && !c->second.pecHi)
					u.row.push_back({ghost(hiGhost[ek], le[i].d, q), le[i].sign});
			}
			((part==0) ? currOf : ghostCurrOf)[fk] = m_Curr.size();
			m_Curr.push_back(u);
		}
	}

	// the voltage rows: the faces around each affected edge, as Engine::UpdateVoltages(); a changed face by the part(s) whose row reads this unknown
	auto readsVolt = [&](const Unknown& f, const Ref& v) {
		for (const auto& e : f.row)
			if ((e.first.ghost==v.ghost) && (e.first.n==v.n) && (e.first.pos[0]==v.pos[0]) && (e.first.pos[1]==v.pos[1]) && (e.first.pos[2]==v.pos[2]))
				return true;
		return false;
	};
	for (uint64_t ek : affectedEdges)
	{
		int n;
		unsigned int p[3];
		FromKey(ek, n, p);
		const int nP = (n+1)%3, nPP = (n+2)%3;
		std::vector<size_t> us;
		if (m_CutEdges.count(ek))
		{
			if (voltOf.count(ek))
				us.push_back(voltOf[ek]);
			if (ghostVoltOf.count(ek))
				us.push_back(ghostVoltOf[ek]);
		}
		else
		{
			// an uncut edge of a split face; PEC (on a sheet) stays PEC
			if (std::find(m_PECEdges.begin(), m_PECEdges.end(), ek)!=m_PECEdges.end())
				continue;
			FDTD_FLOAT C, G;
			op->GetECPair(0, n, p, C, G);
			auto pe = m_PartEdges.find(ek);
			auto eK = m_EdgeK.find(ek);
			if (eK!=m_EdgeK.end())
			{
				C *= eK->second;   // near a sheet's border (on it too, partly): the field there
				G *= eK->second;
			}
			else if (pe!=m_PartEdges.end())
			{
				const double f = std::max(pe->second, EnvDouble("OPENEMS_SHEET_PEFLOOR", 0));
				C /= f;
				G /= f;
			}
			voltOf[ek] = m_Volt.size();
			us.push_back(m_Volt.size());
			m_Volt.push_back({engine(n, p), 0, 0, C, G, {}});
		}
		// +I(nPP, p) -I(nPP, p-nP) -I(nP, p) +I(nP, p-nPP); at a first line both terms of that pair cancel
		struct Term {int f; int back; int8_t sign;};
		const Term terms[4] = {{nPP, -1, +1}, {nPP, nP, -1}, {nP, -1, -1}, {nP, nPP, +1}};
		for (size_t ui : us)
		{
			Unknown& u = m_Volt[ui];
			for (const Term& tm : terms)
			{
				const int pairAxis = (tm.f==nPP) ? nP : nPP;
				if (p[pairAxis]==0)
					continue;
				unsigned int q[3] = {p[0], p[1], p[2]};
				if (tm.back>=0)
					--q[tm.back];
				const int fP = (tm.f+1)%3, fPP = (tm.f+2)%3;
				if ((q[fP]+1>=N[fP]) || (q[fPP]+1>=N[fPP]))
					continue;
				const uint64_t fk = Key(tm.f, q);
				auto a = currOf.find(fk);
				if (a==currOf.end())
				{
					u.row.push_back({engine(tm.f, q), tm.sign});
					continue;
				}
				if (readsVolt(m_Curr[a->second], u.at))
					u.row.push_back({m_Curr[a->second].at, tm.sign});
				auto g = ghostCurrOf.find(fk);
				if ((g!=ghostCurrOf.end()) && readsVolt(m_Curr[g->second], u.at))
					u.row.push_back({m_Curr[g->second].at, tm.sign});
			}
		}
	}
}

double Operator_Ext_ConformalSheet::MaxEigenvalue() const
{
	// the circuit near the changed elements: the engine's edges and faces in their box (plus 2 lines), the changed
	// ones and the ghosts as the unknowns say; the largest eigenvalue of C^-1 K^T L^-1 K by power iteration
	if (m_Volt.empty() && m_Curr.empty())
		return 0;   // nothing changed but PEC edges and loss: the mesh's timestep holds
	Operator* op = m_Op;
	const unsigned int* N = op->numLines;
	unsigned int lo[3] = {N[0], N[1], N[2]}, hi[3] = {0, 0, 0};
	for (const std::vector<Unknown>* v : {&m_Volt, &m_Curr})
		for (const Unknown& u : *v)
			for (int d=0; d<3; ++d)
			{
				lo[d] = std::min(lo[d], u.at.pos[d]);
				hi[d] = std::max(hi[d], u.at.pos[d]);
			}
	for (int d=0; d<3; ++d)
	{
		lo[d] = (lo[d]>2) ? lo[d]-2 : 0;
		hi[d] = std::min(hi[d]+2, N[d]-1);
	}
	const long M[3] = {hi[0]-lo[0]+1, hi[1]-lo[1]+1, hi[2]-lo[2]+1};
	const size_t nodes = (size_t)M[0]*M[1]*M[2];
	auto local = [&](int n, const unsigned int p[3]) -> long {
		for (int d=0; d<3; ++d)
			if ((p[d]<lo[d]) || (p[d]>hi[d]))
				return -1;
		return (long)n*nodes + ((long)(p[0]-lo[0])*M[1] + (p[1]-lo[1]))*M[2] + (p[2]-lo[2]);
	};
	const size_t nE = 3*nodes + m_numGhost[0], nF = 3*nodes + m_numGhost[1];
	auto id = [&](const Ref& r, bool curr) -> long {
		if (r.ghost>=0)
			return 3*(long)nodes + r.ghost;
		(void)curr;
		return local(r.n, r.pos);
	};
	std::vector<double> Cinv(nE, 0), Linv(nF, 0);
	std::vector<uint8_t> changedE(nE, 0), changedF(nF, 0);
	// rows of the faces: standard, then the changed ones replace theirs
	std::vector<std::vector<std::pair<long, int8_t>>> rows(nF);
	unsigned int p[3];
	for (p[0]=lo[0]; p[0]<=hi[0]; ++p[0])
		for (p[1]=lo[1]; p[1]<=hi[1]; ++p[1])
			for (p[2]=lo[2]; p[2]<=hi[2]; ++p[2])
				for (int n=0; n<3; ++n)
				{
					const int nP = (n+1)%3, nPP = (n+2)%3;
					const long e = local(n, p);
					if (p[n]+1<N[n])
					{
						const double C = op->GetEC(Operator::EC_CAP, n, p);
						Cinv[e] = (C>0) ? 1/C : 0;
					}
					if ((p[nP]+1<N[nP]) && (p[nPP]+1<N[nPP]))
					{
						const double L = op->GetEC(Operator::EC_IND, n, p);
						Linv[e] = (L>0) ? 1/L : 0;
						unsigned int q[3];
						const int dd[4] = {nPP, nPP, nP, nP};
						const int s1[4] = {0, 1, 0, 0}, s2[4] = {0, 0, 0, 1};
						const int8_t sg[4] = {+1, -1, -1, +1};
						for (int i=0; i<4; ++i)
						{
							q[0] = p[0]; q[1] = p[1]; q[2] = p[2];
							q[nP] += s1[i];
							q[nPP] += s2[i];
							const long k = local(dd[i], q);
							if (k>=0)
								rows[e].push_back({k, sg[i]});
						}
					}
				}
	for (uint64_t k : m_PECEdges)
	{
		int n;
		unsigned int q[3];
		FromKey(k, n, q);
		const long e = local(n, q);
		if (e>=0)
			Cinv[e] = 0;
	}
	for (const auto& ce : m_CutEdges)
	{
		int n;
		unsigned int q[3];
		FromKey(ce.first, n, q);
		const long e = local(n, q);
		if ((e>=0) && ce.second.pecLo)
			Cinv[e] = 0;
	}
	for (const Unknown& u : m_Volt)
	{
		const long e = id(u.at, false);
		if (e>=0)
			Cinv[e] = (u.ec0>0) ? 1/u.ec0 : 0;
	}
	for (const Unknown& u : m_Curr)
	{
		const long f = id(u.at, true);
		if (f<0)
			continue;
		Linv[f] = (u.ec0>0) ? 1/u.ec0 : 0;
		rows[f].clear();
		for (const auto& e : u.row)
		{
			const long k = id(e.first, false);
			if (k>=0)
				rows[f].push_back({k, e.second});
		}
	}
	std::vector<double> V(nE), I(nF), W(nE);
	std::mt19937 rng(7);
	std::uniform_real_distribution<double> uni(0.5, 1.5);
	for (size_t i=0; i<nE; ++i)
		V[i] = (Cinv[i]>0) ? uni(rng) : 0;
	double lambda = 0, last = 0;
	const int iterations = (int)EnvDouble("OPENEMS_CONFORMAL_ITER", 1000);
	// The iteration on the build threads with the serial loop's arithmetic: the face currents and the edge voltages are
	// independent per element; the sums num and den are added up in element order after each pass, and each edge gathers
	// its K^T terms in the order the serial scatter over the faces added them (cols, by face, then by position in its row).
	// the rows packed (index and sign in arrays of their own, as the iteration reads them)
	std::vector<size_t> rowStart(nF+1, 0);
	for (size_t f=0; f<nF; ++f)
		rowStart[f+1] = rowStart[f] + rows[f].size();
	std::vector<uint32_t> rowIdx(rowStart[nF]);
	std::vector<int8_t> rowSgn(rowStart[nF]);
	for (size_t f=0; f<nF; ++f)
		for (size_t j=0; j<rows[f].size(); ++j)
		{
			rowIdx[rowStart[f]+j] = (uint32_t)rows[f][j].first;
			rowSgn[rowStart[f]+j] = rows[f][j].second;
		}
	std::vector<size_t> colStart(nE+1, 0);
	for (size_t f=0; f<nF; ++f)
		for (const auto& e : rows[f])
			++colStart[e.first+1];
	for (size_t i=0; i<nE; ++i)
		colStart[i+1] += colStart[i];
	std::vector<uint32_t> colIdx(colStart[nE]);
	std::vector<int8_t> colSgn(colStart[nE]);
	{
		std::vector<size_t> fill(colStart.begin(), colStart.end()-1);
		for (size_t f=0; f<nF; ++f)
			for (const auto& e : rows[f])
			{
				colIdx[fill[e.first]] = (uint32_t)f;
				colSgn[fill[e.first]++] = e.second;
			}
	}
	rows.clear();
	rows.shrink_to_fit();
	std::vector<double> numc(nF), denc(nE);
	std::vector<double> mxT(op->GetBuildThreads()+1);
	int it;
	for (it=0; it<iterations; ++it)
	{
		op->ParallelFor(nF, [&](unsigned int, size_t b, size_t e) {
			for (size_t f=b; f<e; ++f)
			{
				if (Linv[f]==0)
				{
					I[f] = 0;
					numc[f] = 0;
					continue;
				}
				double k = 0;
				for (size_t j=rowStart[f]; j<rowStart[f+1]; ++j)
					k += rowSgn[j]*V[rowIdx[j]];
				I[f] = Linv[f]*k;
				numc[f] = k*k*Linv[f];
			}
		});
		double num = 0, den = 0, mx = 0;
		for (size_t f=0; f<nF; ++f)
			if (Linv[f]!=0)
				num += numc[f];
		std::fill(mxT.begin(), mxT.end(), 0.0);
		op->ParallelFor(nE, [&](unsigned int t, size_t b, size_t e) {
			double m = 0;
			for (size_t i=b; i<e; ++i)
			{
				if (Cinv[i]==0)
				{
					W[i] = 0;
					continue;
				}
				double w = 0;
				for (size_t c=colStart[i]; c<colStart[i+1]; ++c)
					if (I[colIdx[c]]!=0)
						w += colSgn[c]*I[colIdx[c]];
				denc[i] = V[i]*V[i]/Cinv[i];
				W[i] = w*Cinv[i];
				m = std::max(m, std::fabs(W[i]));
			}
			mxT[t] = m;
		});
		for (size_t i=0; i<nE; ++i)
			if (Cinv[i]!=0)
				den += denc[i];
		for (double m : mxT)
			mx = std::max(mx, m);
		lambda = (den>0) ? num/den : 0;
		if (mx==0)
			break;
		op->ParallelFor(nE, [&](unsigned int, size_t b, size_t e) {
			for (size_t i=b; i<e; ++i)
				V[i] = W[i]/mx;
		});
		if (it%20==19)
		{
			if ((it>=99) && (std::fabs(lambda-last)<=1e-5*lambda))
				break;
			last = lambda;
		}
	}
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "Operator_Ext_ConformalSheet: highest frequency of the cut cells " << sqrt(lambda)/(2*M_PI) << " Hz (" << it << " power iterations on "
				  << nE << " voltages)" << std::endl;
	return lambda;
}

bool Operator_Ext_ConformalSheet::BuildECExtension(double& dT)
{
	if (m_Tri.empty() || !FindCuts())
		return false;
	BuildUnknowns();
	m_dT0 = dT;
	const double lambda = MaxEigenvalue();
	if (lambda>0)
	{
		m_dTPower = EnvDouble("OPENEMS_CONFORMAL_DTSAFETY", 0.85) * 2/sqrt(lambda);
		dT = std::min(dT, m_dTPower);
	}
	return true;
}

bool Operator_Ext_ConformalSheet::BuildExtension()
{
	Operator* op = m_Op;
	// a cut cell in an absorbing boundary (PML, Mur) would be updated twice, its extension overwriting
	// ours: the run grows without bound. Refuse rather than run it
	for (std::vector<Unknown>* v : {&m_Volt, &m_Curr})
		for (const Unknown& u : *v)
			for (int d=0; d<3; ++d)
			{
				const unsigned int lo = op->GetBCSize(2*d), hi = op->GetBCSize(2*d+1);
				const unsigned int N = op->GetNumberOfLines(d, true);
				if ((u.at.pos[d]<lo) || (u.at.pos[d]+hi+1>N))
				{
					std::cerr << "Operator_Ext_ConformalSheet: a conformal sheet reaches into the absorbing boundary along "
						<< "xyz"[d] << " (line " << u.at.pos[d] << " of " << N << ", boundary " << lo << "/" << hi
						<< " lines): move it inside or enlarge the domain" << std::endl;
					exit(1);
				}
			}
	const double dT = op->GetTimestep();
	for (std::vector<Unknown>* v : {&m_Volt, &m_Curr})
		for (Unknown& u : *v)
			Coeffs_FromEC(u.ec0, u.ec1, dT, u.self, u.curl);
	// the sheet's loss in faces the engine keeps
	for (const auto& el : m_EdgeLoss)
	{
		int n;
		unsigned int p[3];
		FromKey(el.first, n, p);
		FDTD_FLOAT Lv, Rv, ii, iv;
		op->GetECPair(1, n, p, Lv, Rv);
		if (Lv<=0)
			continue;
		Coeffs_FromEC(Lv, Rv + (FDTD_FLOAT)el.second, dT, ii, iv);
		op->SetII(n, p[0], p[1], p[2], ii);
		op->SetIV(n, p[0], p[1], p[2], iv);
	}
	// the engine leaves these alone
	for (const Unknown& u : m_Volt)
		if (u.at.ghost<0)
		{
			op->SetVV(u.at.n, u.at.pos[0], u.at.pos[1], u.at.pos[2], 0);
			op->SetVI(u.at.n, u.at.pos[0], u.at.pos[1], u.at.pos[2], 0);
		}
	for (const Unknown& u : m_Curr)
		if (u.at.ghost<0)
		{
			op->SetII(u.at.n, u.at.pos[0], u.at.pos[1], u.at.pos[2], 0);
			op->SetIV(u.at.n, u.at.pos[0], u.at.pos[1], u.at.pos[2], 0);
		}
	std::vector<uint64_t> pec(m_PECEdges);
	for (const auto& ce : m_CutEdges)
		if (ce.second.pecLo)
			pec.push_back(ce.first);
	for (uint64_t k : pec)
	{
		int n;
		unsigned int p[3];
		FromKey(k, n, p);
		op->SetVV(n, p[0], p[1], p[2], 0);
		op->SetVI(n, p[0], p[1], p[2], 0);
	}
	return true;
}

Engine_Extension* Operator_Ext_ConformalSheet::CreateEngineExtention()
{
	return new Engine_Ext_ConformalSheet(this);
}

void Operator_Ext_ConformalSheet::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Triangles\t\t: " << m_Tri.size() << std::endl;
	ostr << " Triangles on a mesh plane, moved off\t: " << m_numSnapped << ", " << m_numMoved << std::endl;
	ostr << " Edges, faces partly on a sheet: " << m_PartEdges.size() << ", " << m_PartFaces.size() << std::endl;
	ostr << " Free borders on mesh planes: " << m_numBorder << " segments; edges, faces corrected: " << m_EdgeK.size() << ", " << m_FaceK.size() << std::endl;
	ostr << " Cut edges, faces\t: " << m_CutEdges.size() << ", " << m_SplitFaces.size() << " (" << m_numClamped << " face parts at the minimum area, "
		 << m_numPECParts << " edge parts PEC)" << std::endl;
	ostr << " Edges on a sheet\t: " << m_PECEdges.size() << std::endl;
	ostr << " Unknowns\t\t: " << m_Volt.size() << " voltages, " << m_Curr.size() << " currents (" << m_numGhost[0] << ", " << m_numGhost[1] << " of the extension)" << std::endl;
	{
		size_t per[3] = {0, 0, 0}, ends = 0;
		for (const auto& ce : m_CutEdges)
		{
			int n;
			unsigned int p[3];
			FromKey(ce.first, n, p);
			++per[n];
			ends += ce.second.pecLo || ce.second.pecHi;
			if (std::getenv("OPENEMS_SHEET_DEBUG") && (n==2))
				ostr << "  z edge " << p[0] << " " << p[1] << " " << p[2] << " t " << ce.second.t << std::endl;
		}
		ostr << " Cut edges x/y/z\t: " << per[0] << "/" << per[1] << "/" << per[2] << ", " << ends << " with a PEC end" << std::endl;
	}
	if (std::getenv("OPENEMS_SHEET_DEBUG"))
		for (const auto& pe : m_PartEdges)
		{
			int n;
			unsigned int p[3];
			FromKey(pe.first, n, p);
			ostr << "  edge partly on a sheet: dir " << n << " at " << m_Op->GetDiscLine(0, p[0]) << " " << m_Op->GetDiscLine(1, p[1])
				 << " " << m_Op->GetDiscLine(2, p[2]) << ", free " << pe.second << std::endl;
		}
	if (m_numMulti)
		ostr << " Edges crossed more than once: " << m_numMulti << " (metal between the crossings)" << std::endl;
	if (m_dTPower>0)
		ostr << " Timestep (s)\t\t: " << m_dTPower << " cut cells, " << m_dT0 << " mesh" << std::endl;
}
