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
#include <mutex>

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

bool Operator_Ext_Conformal::BuildECExtension()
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
							const float f = edgeFree(n, pos);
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
							if (free<S*S)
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
	return true;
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
	ostr << " Partial faces\t\t: " << m_numEdges[1] << "  (at the minimum fraction " << m_AMin << ": " << m_numClamped << ")" << std::endl;
}
