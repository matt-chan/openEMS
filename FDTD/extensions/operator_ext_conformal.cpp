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

#include "operator_ext_conformal.h"
#include "FDTD/operator.h"
#include "ContinuousStructure.h"
#include "CSProperties.h"
#include "CSPrimitives.h"

#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <string>
#include "tools/global.h"

static double EnvDouble(const char* name, double def)
{
	const char* v = std::getenv(name);
	return (v && *v) ? std::atof(v) : def;
}

bool Operator_Ext_Conformal::IsConformal(CSProperties* prop)
{
	if ((prop==NULL) || (prop->GetType()!=CSProperties::METAL))
		return false;
	static const bool all = EnvDouble("OPENEMS_CONFORMAL", 0)!=0;
	if (all)
		return true;
	return prop->ExistAttribute("Conformal") && (std::atof(prop->GetAttributeValue("Conformal").c_str())!=0);
}

bool Operator_Ext_Conformal::HasConformal(ContinuousStructure* CSX)
{
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::METAL))
		if (IsConformal(prop))
			return true;
	return false;
}

Operator_Ext_Conformal::Operator_Ext_Conformal(Operator* op) : Operator_Extension(op)
{
	m_EMin = EnvDouble("OPENEMS_CONFORMAL_EMIN", m_EMin);
	m_AMin = EnvDouble("OPENEMS_CONFORMAL_AMIN", m_AMin);
	m_FaceSamples = std::max(2, (int)EnvDouble("OPENEMS_CONFORMAL_FACE_SAMPLES", m_FaceSamples));
}

bool Operator_Ext_Conformal::BuildECExtension(double& dT)
{
	Operator* op = m_Op;
	ContinuousStructure* CSX = op->CSX;
	const unsigned int* numLines = op->numLines;

	// the nodes near a conformal metal: the bounding box of its primitives, one line more on each side
	unsigned int lo[3] = {numLines[0], numLines[1], numLines[2]}, hi[3] = {0, 0, 0};
	bool any = false;
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::METAL))
	{
		if (!IsConformal(prop))
			continue;
		for (size_t i=0; i<prop->GetQtyPrimitives(); ++i)
		{
			double bb[6];
			CSPrimitives* prim = prop->GetPrimitive(i);
			bool ok = prim->GetBoundBox(bb);
			for (int n=0; n<3; ++n)
			{
				unsigned int a = 0, b = numLines[n]-1;
				if (ok)
				{
					const double l0 = std::min(bb[2*n], bb[2*n+1]), l1 = std::max(bb[2*n], bb[2*n+1]);
					while ((a+1<numLines[n]) && (op->GetDiscLine(n, a+1)<l0))
						++a;
					while ((b>0) && (op->GetDiscLine(n, b-1)>l1))
						--b;
					a = (a>0) ? a-1 : 0;
					b = std::min(b+1, numLines[n]-1);
				}
				lo[n] = std::min(lo[n], a);
				hi[n] = std::max(hi[n], b);
			}
			any = true;
		}
	}
	if (!any)
		return false;

	const unsigned int SF = m_FaceSamples;
	const double emin = m_EMin, amin = m_AMin;
	struct Change {unsigned int pos[3]; uint8_t n; uint8_t kind; float frac;};   // kind 0: edge, 1: face
	std::vector<std::vector<Change> > found(op->GetBuildThreads());

	op->ParallelFor(hi[0]-lo[0]+1, [&](unsigned int thread, size_t begin, size_t end) {
		std::vector<Change>& out = found[thread];
		unsigned int pos[3];
		double c[3];
		for (pos[0]=lo[0]+begin; pos[0]<lo[0]+end; ++pos[0])
			for (pos[1]=lo[1]; pos[1]<=hi[1]; ++pos[1])
			{
				std::vector<CSPrimitives*> vPrims = op->GetPrimitivesBoundBox(pos[0], pos[1], -1,
					(CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL));
				// a lumped element (a port) keeps its edges as they are: it reads and drives their voltage
				std::vector<CSPrimitives*> vLumped = op->GetPrimitivesBoundBox(pos[0], pos[1], -1, CSProperties::LUMPED_ELEMENT);
				auto inLumped = [&](const double* p) {
					return !vLumped.empty() && (CSX->GetPropertyByCoordPriority(p, vLumped, false)!=NULL);
				};
				auto inMetal = [&](const double* p) {
					return IsConformal(CSX->GetPropertyByCoordPriority(p, vPrims, false));
				};
				// the free fraction of the segment [x0, x1] along d through p: 9 points, the crossings between
				// them by bisection (a feature narrower than an eighth of the segment may be missed)
				auto lineFree = [&](double* p, int d, double x0, double x1) {
					const int N = 8;
					bool m[N+1];
					for (int i=0; i<=N; ++i)
					{
						p[d] = x0 + (x1-x0)*i/N;
						m[i] = inMetal(p);
					}
					double free = 0;
					const double w = (x1-x0)/N;
					for (int i=0; i<N; ++i)
					{
						if (m[i]==m[i+1])
						{
							free += m[i] ? 0 : w;
							continue;
						}
						double a = x0 + w*i, b = a + w;   // m(a) = m[i], m(b) = m[i+1]
						for (int k=0; k<8; ++k)
						{
							p[d] = 0.5*(a+b);
							if (inMetal(p)==m[i])
								a = p[d];
							else
								b = p[d];
						}
						const double x = 0.5*(a+b) - (x0 + w*i);
						free += m[i] ? (w-x) : x;
					}
					return free/(x1-x0);
				};
				// the free fraction of the edge d at q (below emin: none, it is PEC)
				auto edgeFree = [&](int d, const unsigned int* q) {
					double e[3];
					e[(d+1)%3] = op->GetDiscLine((d+1)%3, q[(d+1)%3]);
					e[(d+2)%3] = op->GetDiscLine((d+2)%3, q[(d+2)%3]);
					const float f = (float)lineFree(e, d, op->GetDiscLine(d, q[d]), op->GetDiscLine(d, q[d]+1));
					return (f<emin) ? 0.0f : f;
				};
				for (pos[2]=lo[2]; pos[2]<=hi[2]; ++pos[2])
					for (int n=0; n<3; ++n)
					{
						const int nP = (n+1)%3, nPP = (n+2)%3;
						const bool hasN = pos[n]+1<numLines[n], hasP = pos[nP]+1<numLines[nP], hasPP = pos[nPP]+1<numLines[nPP];
						// the edge n from pos to pos+1 along n
						if (hasN)
						{
							double m[3];
							for (int k=0; k<3; ++k)
								m[k] = op->GetDiscLine(k, pos[k]);
							m[n] = 0.5*(m[n] + op->GetDiscLine(n, pos[n]+1));
							const float f = inLumped(m) ? 1.0f : edgeFree(n, pos);
							if (f<1)
								out.push_back({{pos[0], pos[1], pos[2]}, (uint8_t)n, 0, f});
						}
						// the face normal to n at pos, spanned by the edges nP and nPP: the current n through it
						if (hasP && hasPP)
						{
							const double a0 = op->GetDiscLine(nP, pos[nP]), a1 = op->GetDiscLine(nP, pos[nP]+1);
							const double b0 = op->GetDiscLine(nPP, pos[nPP]), b1 = op->GetDiscLine(nPP, pos[nPP]+1);
							c[n] = op->GetDiscLine(n, pos[n]);
							// the mean of SF lines along nPP, at the centres of SF strips across nP
							double area = 0;
							for (unsigned int k=0; k<SF; ++k)
							{
								c[nP] = a0 + (a1-a0)*(k+0.5)/SF;
								area += lineFree(c, nPP, b0, b1);
							}
							const float free = (float)(area/SF);
							c[nP] = 0.5*(a0+a1);
							c[nPP] = 0.5*(b0+b1);
							if ((free<1) && !inLumped(c))
								out.push_back({{pos[0], pos[1], pos[2]}, (uint8_t)n, 1, free});
						}
					}
			}
	});

	// apply, one thread (SetEC())
	for (const std::vector<Change>& v : found)
		for (const Change& ch : v)
		{
			m_Cut.push_back({{ch.pos[0], ch.pos[1], ch.pos[2]}});
			const int n = ch.n;
			const unsigned int* pos = ch.pos;
			if (ch.kind==0)
			{
				if (ch.frac<=0)
				{
					m_PEC.push_back({{pos[0], pos[1], pos[2]}, ch.frac, (uint8_t)n});
					continue;
				}
				const double ec[4] = {op->GetEC(Operator::EC_CAP, n, pos)/ch.frac, op->GetEC(Operator::EC_CON, n, pos)/ch.frac, 0, 0};
				op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec, true);
				++m_numEdges[0];
			}
			else
			{
				if (ch.frac<=0)
					continue;   // a face all in the metal: its edges are PEC
				// a small free area makes the face stiff, the timestep short: at least amin of it
				double a = ch.frac;
				if (a<amin)
				{
					a = amin;
					++m_numClamped;
				}
				const double ec[4] = {0, 0, op->GetEC(Operator::EC_IND, n, pos)*a, op->GetEC(Operator::EC_RES, n, pos)*a};
				op->SetEC(n, pos, (1u<<Operator::EC_IND) | (1u<<Operator::EC_RES), ec, true);
				++m_numEdges[1];
			}
		}

	// the timestep of the changed circuit values
	m_dT0 = dT;
	const char* mode = std::getenv("OPENEMS_CONFORMAL_DT");
	if (mode && (std::string(mode)=="rennings"))
	{
		op->CalcTimestep();   // sets dT (the operator's)
		dT = std::min(dT, m_dT0);
	}
	else
	{
		for (int n=0; n<3; ++n)
		{
			lo[n] = (lo[n]>2) ? lo[n]-2 : 0;
			hi[n] = std::min(hi[n]+2, numLines[n]-1);
		}
		const double lambda = MaxEigenvalue(lo, hi);
		m_dTPower = EnvDouble("OPENEMS_CONFORMAL_DTSAFETY", 0.85) * 2/sqrt(lambda);
		dT = std::min(dT, m_dTPower);
	}
	return true;
}

double Operator_Ext_Conformal::MaxEigenvalue(const unsigned int lo[3], const unsigned int hi[3]) const
{
	// the largest eigenvalue of C^-1 K^T L^-1 K on the voltages of the edges near the cut cells (the others 0):
	// the square of the highest angular frequency of the circuit there, by power iteration; the leapfrog
	// update is stable below dT = 2/sqrt(lambda). The nodes: those within 2 lines of a changed edge or face.
	Operator* op = m_Op;
	const long N[3] = {hi[0]-lo[0]+1, hi[1]-lo[1]+1, hi[2]-lo[2]+1};
	const size_t num = (size_t)N[0]*N[1]*N[2];
	const long sx = N[1]*N[2], sy = N[2];
	const long stride[3] = {sx, sy, 1};
	auto idx = [&](long x, long y, long z) {return (size_t)((x*N[1] + y)*N[2] + z);};

	// the active nodes: the cut ones, grown by 2 along each axis
	std::vector<uint8_t> mark(num, 0);
	for (const Pos& c : m_Cut)
		if ((c.p[0]>=lo[0]) && (c.p[0]<=hi[0]) && (c.p[1]>=lo[1]) && (c.p[1]<=hi[1]) && (c.p[2]>=lo[2]) && (c.p[2]<=hi[2]))
			mark[idx(c.p[0]-lo[0], c.p[1]-lo[1], c.p[2]-lo[2])] = 1;
	for (int d=0; d<3; ++d)
		for (int pass=0; pass<2; ++pass)
		{
			std::vector<uint8_t> next(mark);
			for (size_t i=0; i<num; ++i)
				if (mark[i])
				{
					const long q = (long)(i/stride[d]) % N[d];
					if (q>0)
						next[i-stride[d]] = 1;
					if (q+1<N[d])
						next[i+stride[d]] = 1;
				}
			mark.swap(next);
		}
	std::vector<int32_t> cid(num, -1);
	std::vector<size_t> act;
	for (size_t i=0; i<num; ++i)
		if (mark[i])
		{
			cid[i] = (int32_t)act.size();
			act.push_back(i);
		}
	mark.clear(); mark.shrink_to_fit();
	const size_t na = act.size();
	if (na==0)
		return 0;

	std::vector<float> C(3*na, 0), iL(3*na, 0);
	std::vector<double> V(3*na, 0), I(3*na, 0), W(3*na, 0);
	std::vector<int32_t> nb(6*na, -1);   // the active neighbours +x, +y, +z, -x, -y, -z
	for (size_t j=0; j<na; ++j)
	{
		const size_t i = act[j];
		const long q[3] = {(long)(i/sx), (long)((i/sy)%N[1]), (long)(i%N[2])};
		unsigned int pos[3];
		for (int k=0; k<3; ++k)
			pos[k] = lo[k] + q[k];
		for (int d=0; d<3; ++d)
		{
			if (q[d]+1<N[d])
				nb[6*j+d] = cid[i+stride[d]];
			if (q[d]>0)
				nb[6*j+3+d] = cid[i-stride[d]];
		}
		for (int n=0; n<3; ++n)
		{
			const int nP = (n+1)%3, nPP = (n+2)%3;
			if (q[n]+1<N[n])
			{
				C[3*j+n] = op->GetEC(Operator::EC_CAP, n, pos);
				V[3*j+n] = (C[3*j+n]>0) ? 1.0 + 0.1*((i*2654435761u + n) % 97)/97.0 : 0;   // a start with every mode in it
			}
			if ((q[nP]+1<N[nP]) && (q[nPP]+1<N[nPP]))
			{
				const double L = op->GetEC(Operator::EC_IND, n, pos);
				iL[3*j+n] = (L>0) ? 1/L : 0;
			}
		}
	}
	cid.clear(); cid.shrink_to_fit();
	// the edges this extension makes PEC stay 0
	{
		std::vector<int32_t> look;   // via a sorted search over act
		for (const Edge& e : m_PEC)
		{
			if ((e.pos[0]<lo[0]) || (e.pos[0]>hi[0]) || (e.pos[1]<lo[1]) || (e.pos[1]>hi[1]) || (e.pos[2]<lo[2]) || (e.pos[2]>hi[2]))
				continue;
			const size_t i = idx(e.pos[0]-lo[0], e.pos[1]-lo[1], e.pos[2]-lo[2]);
			auto it = std::lower_bound(act.begin(), act.end(), i);
			if ((it==act.end()) || (*it!=i))
				continue;
			const size_t j = it - act.begin();
			C[3*j+e.n] = 0;
			V[3*j+e.n] = 0;
		}
	}

	auto val = [](const std::vector<double>& F, int32_t j, int n) {return (j<0) ? 0.0 : F[3*(size_t)j+n];};
	double lambda = 0, last = 0;
	int it = 0;
	const int iterations = (int)EnvDouble("OPENEMS_CONFORMAL_ITER", 1000);
	const unsigned int T = op->GetBuildThreads();
	std::vector<double> part(3*T);
	for (it=0; it<iterations; ++it)
	{
		std::fill(part.begin(), part.end(), 0.0);
		// I = L^-1 K V on the faces; num = V^T K^T L^-1 K V
		op->ParallelFor(na, [&](unsigned int t, size_t b, size_t e) {
			for (size_t j=b; j<e; ++j)
				for (int n=0; n<3; ++n)
				{
					const float il = iL[3*j+n];
					if (il==0)
						continue;
					const int nP = (n+1)%3, nPP = (n+2)%3;
					const double k = V[3*j+nP] - val(V, nb[6*j+nPP], nP) - V[3*j+nPP] + val(V, nb[6*j+nP], nPP);
					I[3*j+n] = il*k;
					part[3*t] += k*k*il;
				}
		});
		// W = C^-1 K^T I on the edges; den = V^T C V
		op->ParallelFor(na, [&](unsigned int t, size_t b, size_t e) {
			double mx = 0;
			for (size_t j=b; j<e; ++j)
				for (int n=0; n<3; ++n)
				{
					const float c = C[3*j+n];
					if (c==0)
						continue;
					const int nP = (n+1)%3, nPP = (n+2)%3;
					const double k = I[3*j+nPP] - val(I, nb[6*j+3+nP], nPP) - I[3*j+nP] + val(I, nb[6*j+3+nPP], nP);
					W[3*j+n] = k/c;
					part[3*t+1] += c*V[3*j+n]*V[3*j+n];
					mx = std::max(mx, std::fabs(W[3*j+n]));
				}
			part[3*t+2] = std::max(part[3*t+2], mx);
		});
		double nu = 0, de = 0, norm = 0;
		for (unsigned int t=0; t<T; ++t)
		{
			nu += part[3*t];
			de += part[3*t+1];
			norm = std::max(norm, part[3*t+2]);
		}
		lambda = (de>0) ? nu/de : 0;
		if (norm==0)
			break;
		op->ParallelFor(na, [&](unsigned int, size_t b, size_t e) {
			for (size_t j=3*b; j<3*e; ++j)
				V[j] = W[j]/norm;
		});
		// converged: no change over 20 iterations
		if (it%20==19)
		{
			if ((it>=99) && (std::fabs(lambda-last)<=1e-5*lambda))
				break;
			last = lambda;
		}
	}
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "Operator_Ext_Conformal: highest frequency of the cut cells " << sqrt(lambda)/(2*M_PI) << " Hz (" << it << " power iterations on "
				  << na << " nodes)" << std::endl;
	return lambda;
}

bool Operator_Ext_Conformal::BuildExtension()
{
	for (const Edge& e : m_PEC)
	{
		m_Op->SetVV(e.n, e.pos[0], e.pos[1], e.pos[2], 0);
		m_Op->SetVI(e.n, e.pos[0], e.pos[1], e.pos[2], 0);
	}
	return (m_numEdges[0]+m_numEdges[1]+m_PEC.size())>0;   // no engine part
}

void Operator_Ext_Conformal::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Partial edges\t\t: " << m_numEdges[0] << "  (PEC: " << m_PEC.size() << ")" << std::endl;
	ostr << " Timestep\t\t: " << m_dT0 << " s of the mesh, " << m_dTPower << " s of the cut cells (0: Rennings)" << std::endl;
	ostr << " Partial faces\t\t: " << m_numEdges[1] << "  (at the minimum fraction " << m_AMin << ": " << m_numClamped << ")" << std::endl;
}
