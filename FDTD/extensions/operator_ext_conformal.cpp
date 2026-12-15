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
	m_Samples = std::max(2, (int)EnvDouble("OPENEMS_CONFORMAL_SAMPLES", m_Samples));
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

	const unsigned int S = m_Samples;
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
				// the free fraction of the edge d at q (below emin: none, it is PEC)
				auto edgeFree = [&](int d, const unsigned int* q) {
					double e[3];
					const double x0 = op->GetDiscLine(d, q[d]), x1 = op->GetDiscLine(d, q[d]+1);
					e[(d+1)%3] = op->GetDiscLine((d+1)%3, q[(d+1)%3]);
					e[(d+2)%3] = op->GetDiscLine((d+2)%3, q[(d+2)%3]);
					unsigned int free = 0;
					for (unsigned int s=0; s<S; ++s)
					{
						e[d] = x0 + (x1-x0)*(s+0.5)/S;
						free += !inMetal(e);
					}
					const float f = (float)free/S;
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
							unsigned int free = 0;
							for (unsigned int s=0; s<S; ++s)
							{
								c[nP] = a0 + (a1-a0)*(s+0.5)/S;
								for (unsigned int t=0; t<S; ++t)
								{
									c[nPP] = b0 + (b1-b0)*(t+0.5)/S;
									free += !inMetal(c);
								}
							}
							c[nP] = 0.5*(a0+a1);
							c[nPP] = 0.5*(b0+b1);
							if ((free<S*S) && !inLumped(c))
								out.push_back({{pos[0], pos[1], pos[2]}, (uint8_t)n, 1, (float)free/(S*S)});
						}
					}
			}
	});

	// apply, one thread (SetEC())
	for (const std::vector<Change>& v : found)
		for (const Change& ch : v)
		{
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
	// the largest eigenvalue of C^-1 K^T L^-1 K on the voltages of the edges inside [lo, hi] (the others 0): the
	// square of the highest angular frequency of the circuit there, by power iteration; the leapfrog update is
	// stable below dT = 2/sqrt(lambda)
	Operator* op = m_Op;
	const unsigned int N[3] = {hi[0]-lo[0]+1, hi[1]-lo[1]+1, hi[2]-lo[2]+1};
	const size_t num = (size_t)N[0]*N[1]*N[2];
	auto idx = [&](unsigned int x, unsigned int y, unsigned int z) {return ((size_t)x*N[1] + y)*N[2] + z;};
	std::vector<double> C[3], iL[3], V[3], I[3], W[3];
	for (int n=0; n<3; ++n)
	{
		C[n].assign(num, 0); iL[n].assign(num, 0); V[n].assign(num, 0); I[n].assign(num, 0); W[n].assign(num, 0);
	}
	unsigned int pos[3], p[3];
	for (p[0]=0; p[0]<N[0]; ++p[0])
		for (p[1]=0; p[1]<N[1]; ++p[1])
			for (p[2]=0; p[2]<N[2]; ++p[2])
				for (int n=0; n<3; ++n)
				{
					const int nP = (n+1)%3, nPP = (n+2)%3;
					for (int k=0; k<3; ++k)
						pos[k] = lo[k] + p[k];
					const size_t i = idx(p[0], p[1], p[2]);
					if (p[n]+1<N[n])
					{
						C[n][i] = op->GetEC(Operator::EC_CAP, n, pos);
						V[n][i] = (C[n][i]>0) ? 1.0 + 0.1*((i*2654435761u + n) % 97)/97.0 : 0;   // a start with every mode in it
					}
					if ((p[nP]+1<N[nP]) && (p[nPP]+1<N[nPP]))
					{
						const double L = op->GetEC(Operator::EC_IND, n, pos);
						iL[n][i] = (L>0) ? 1/L : 0;
					}
				}

	// the edges this extension makes PEC stay 0
	for (const Edge& e : m_PEC)
	{
		if ((e.pos[0]<lo[0]) || (e.pos[0]>hi[0]) || (e.pos[1]<lo[1]) || (e.pos[1]>hi[1]) || (e.pos[2]<lo[2]) || (e.pos[2]>hi[2]))
			continue;
		const size_t i = idx(e.pos[0]-lo[0], e.pos[1]-lo[1], e.pos[2]-lo[2]);
		C[e.n][i] = 0;
		V[e.n][i] = 0;
	}

	double lambda = 0;
	const int iterations = (int)EnvDouble("OPENEMS_CONFORMAL_ITER", 600);
	std::vector<double> part(2*op->GetBuildThreads());
	for (int it=0; it<iterations; ++it)
	{
		// I = L^-1 K V on the faces; num = V^T K^T L^-1 K V
		std::fill(part.begin(), part.end(), 0.0);
		op->ParallelFor(N[0], [&](unsigned int t, size_t b, size_t e) {
			for (unsigned int x=b; x<e; ++x)
				for (unsigned int y=0; y<N[1]; ++y)
					for (unsigned int z=0; z<N[2]; ++z)
					{
						const unsigned int q[3] = {x, y, z};
						const size_t i = idx(x, y, z);
						for (int n=0; n<3; ++n)
						{
							if (iL[n][i]==0)
								continue;
							const int nP = (n+1)%3, nPP = (n+2)%3;
							unsigned int a[3] = {q[0], q[1], q[2]}, c[3] = {q[0], q[1], q[2]};
							++a[nPP]; ++c[nP];
							const double k = V[nP][i] - V[nP][idx(a[0], a[1], a[2])] - V[nPP][i] + V[nPP][idx(c[0], c[1], c[2])];
							I[n][i] = iL[n][i]*k;
							part[2*t] += k*k*iL[n][i];
						}
					}
		});
		// W = C^-1 K^T I on the edges; den = V^T C V
		op->ParallelFor(N[0], [&](unsigned int t, size_t b, size_t e) {
			for (unsigned int x=b; x<e; ++x)
				for (unsigned int y=0; y<N[1]; ++y)
					for (unsigned int z=0; z<N[2]; ++z)
					{
						const unsigned int q[3] = {x, y, z};
						const size_t i = idx(x, y, z);
						for (int n=0; n<3; ++n)
						{
							if (C[n][i]==0)
								continue;
							const int nP = (n+1)%3, nPP = (n+2)%3;
							double k = I[nPP][i] - I[nP][i];
							if (q[nP]>0)
							{
								unsigned int a[3] = {q[0], q[1], q[2]};
								--a[nP];
								k -= I[nPP][idx(a[0], a[1], a[2])];
							}
							if (q[nPP]>0)
							{
								unsigned int a[3] = {q[0], q[1], q[2]};
								--a[nPP];
								k += I[nP][idx(a[0], a[1], a[2])];
							}
							W[n][i] = k/C[n][i];
							part[2*t+1] += C[n][i]*V[n][i]*V[n][i];
						}
					}
		});
		double nu = 0, de = 0;
		for (size_t t=0; t<part.size()/2; ++t)
		{
			nu += part[2*t];
			de += part[2*t+1];
		}
		lambda = (de>0) ? nu/de : 0;
		// V = W, normalized
		double norm = 0;
		for (int n=0; n<3; ++n)
			for (size_t i=0; i<num; ++i)
				norm = std::max(norm, std::fabs(W[n][i]));
		if (norm==0)
			break;
		for (int n=0; n<3; ++n)
			for (size_t i=0; i<num; ++i)
				V[n][i] = W[n][i]/norm;
	}
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "Operator_Ext_Conformal: highest frequency of the cut cells " << sqrt(lambda)/(2*M_PI) << " Hz (" << iterations << " power iterations on "
				  << N[0] << "x" << N[1] << "x" << N[2] << " nodes)" << std::endl;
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
