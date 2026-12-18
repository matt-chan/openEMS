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

#include "operator_subgrid.h"
#include "engine_subgrid_box.h"
#include "engine.h"
#include "extensions/operator_ext_excitation.h"
#include "extensions/operator_ext_lumpedRLC.h"
#include "extensions/operator_ext_conformal.h"
#include "extensions/operator_ext_conformalsheet.h"
#include "extensions/operator_ext_lorentzmaterial.h"
#include "tools/useful.h"
#include "CSRectGrid.h"
#include "ContinuousStructure.h"

#include <cmath>
#include <map>
#include <stdexcept>
#include <iostream>
#include <algorithm>

using std::cout;
using std::cerr;
using std::endl;

Operator_SubGrid* Operator_SubGrid::New(const double box[6], unsigned int r, bool coarsen, unsigned int numThreads)
{
	if (r<2)
		throw std::invalid_argument("Operator_SubGrid: the refinement must be at least 2");
	Operator_SubGrid* op = new Operator_SubGrid(box, r, coarsen);
	op->SetNumThreads(numThreads);
	op->Init();
	return op;
}

Operator_SubGrid::Operator_SubGrid(const double box[6], unsigned int r, bool coarsen) : Operator()
{
	m_Coarsen = coarsen;
	for (int n=0; n<6; ++n)
		m_BoxIn[n] = box[n];
	m_r = r;
	m_Fine = NULL;
}

Operator_SubGrid::~Operator_SubGrid()
{
	Delete();
}

void Operator_SubGrid::Init()
{
	Operator::Init();
	m_Fine = Operator::New(m_numThreads);
	if (m_EngineType!=Engine::UNKNOWN)
		m_Fine->SetEngineType(m_EngineType);
	m_Iface = SubGrid_Interface();
}

void Operator_SubGrid::Delete()
{
	delete m_Fine;
	m_Fine = NULL;
}

void Operator_SubGrid::SetEngineType(Engine_Types::EngineType type)
{
	Operator::SetEngineType(type);
	if (m_Fine)
		m_Fine->SetEngineType(type);
}

Engine* Operator_SubGrid::CreateEngine()
{
	if (m_EngineType==Engine::GPU)
		throw std::runtime_error("Operator_SubGrid: a refined box runs on the CPU engines only, so far");
	Operator::CreateEngine();
	Engine* sub = NULL;
	try
	{
		sub = m_Fine->CreateEngine();
		m_Engine->SetSubGrid(sub, new SubGrid_Coupling_Box(m_Engine, sub, this));
	}
	catch (...)
	{
		if (m_Engine->GetSubGridEngine()!=sub)
			delete sub;
		delete m_Engine;
		m_Engine = NULL;
		throw;
	}
	return m_Engine;
}

double Operator_SubGrid::GetNumberCells() const
{
	return Operator::GetNumberCells() + m_Fine->GetNumberCells();
}

void Operator_SubGrid::SetBoundaryCondition(int* BCs)
{
	Operator::SetBoundaryCondition(BCs);
	// the fine grid's surface edges are the coupling's: no boundary condition of its own (-1), so its
	// coefficients still say which of them are in metal
	int none[6] = {-1, -1, -1, -1, -1, -1};
	m_Fine->SetBoundaryCondition(none);
}

void Operator_SubGrid::SetExcitationSignal(Excitation* exc)
{
	m_Fine->SetExcitationSignal(exc);
	Operator::SetExcitationSignal(exc);
}

void Operator_SubGrid::AddExtension(Operator_Extension* op_ext)
{
	Operator::AddExtension(op_ext);
	// the box gets its own of those that act inside it: the sources, lumped elements, conformal metal and
	// sheets, dispersive materials; not the boundary conditions (the box keeps off the domain's boundary)
	bool inside = dynamic_cast<Operator_Ext_Excitation*>(op_ext) || dynamic_cast<Operator_Ext_LumpedRLC*>(op_ext) ||
				  dynamic_cast<Operator_Ext_Conformal*>(op_ext) || dynamic_cast<Operator_Ext_ConformalSheet*>(op_ext) ||
				  dynamic_cast<Operator_Ext_LorentzMaterial*>(op_ext);
	if (!inside)
		return;
	Operator_Extension* child = op_ext->Clone(m_Fine);
	if (child==NULL)
	{
		cerr << "Operator_SubGrid::AddExtension: Warning, the extension " << op_ext->GetExtensionName() << " can not be cloned for the refined box, it acts outside it only" << endl;
		return;
	}
	m_Fine->AddExtension(child);
}

bool Operator_SubGrid::SetGeometryCSX(ContinuousStructure* geo)
{
	CSRectGrid* grid = geo->GetGrid();
	std::vector<double> given[3], coarse[3], fine[3];
	unsigned int f0[3], i1[3];   // the box: its first line in the given ones, its last in the coarse ones
	for (int n=0; n<3; ++n)
	{
		given[n].resize(grid->GetQtyLines(n));
		for (size_t i=0; i<given[n].size(); ++i)
			given[n][i] = grid->GetLine(n, i);
		std::sort(given[n].begin(), given[n].end());
		const std::vector<double>& x = given[n];
		double lo = std::min(m_BoxIn[2*n], m_BoxIn[2*n+1]), hi = std::max(m_BoxIn[2*n], m_BoxIn[2*n+1]);
		unsigned int best0 = 0, best1 = 0;
		for (unsigned int i=0; i<x.size(); ++i)
		{
			if (fabs(x[i]-lo) < fabs(x[best0]-lo))
				best0 = i;
			if (fabs(x[i]-hi) < fabs(x[best1]-hi))
				best1 = i;
		}
		f0[n] = best0;
		i1[n] = best1;
		if (!m_Coarsen)
		{
			// the given lines are the coarse ones; every cell of the box split in r
			coarse[n] = x;
			for (unsigned int i=best0; i<best1; ++i)
				for (unsigned int k=0; k<m_r; ++k)
					fine[n].push_back(x[i] + (x[i+1]-x[i])*k/m_r);
			fine[n].push_back(x[best1]);
		}
		else
		{
			// the given lines are the fine ones; across the box the coarse mesh keeps about every r th
			fine[n].assign(x.begin()+best0, x.begin()+best1+1);
			const unsigned int nf = best1-best0, nc = std::max(1u, (unsigned int)std::lround((double)nf/m_r));
			i1[n] = best0 + nc;
			coarse[n].assign(x.begin(), x.begin()+best0);
			for (unsigned int j=0; j<=nc; ++j)
				coarse[n].push_back(x[best0 + (unsigned int)std::lround((double)j*nf/nc)]);
			coarse[n].insert(coarse[n].end(), x.begin()+best1+1, x.end());
		}
	}

	// this operator on the coarse lines, the fine one on the fine lines; the grid keeps the coarse ones
	for (int n=0; n<3; ++n)
	{
		grid->ClearLines(n);
		for (double v : fine[n])
			grid->AddDiscLine(n, v);
	}
	bool ok = m_Fine->SetGeometryCSX(geo);
	for (int n=0; n<3; ++n)
	{
		grid->ClearLines(n);
		for (double v : coarse[n])
			grid->AddDiscLine(n, v);
	}
	ok = ok && Operator::SetGeometryCSX(geo);
	if (!ok)
		return false;

	for (int n=0; n<3; ++n)
	{
		m_I0[n] = f0[n];
		m_I1[n] = i1[n];
		if ((m_I0[n]<2) || (m_I1[n]+3>numLines[n]) || (m_I1[n]<m_I0[n]+1))
			throw std::runtime_error("Operator_SubGrid: the refined box must hold a cell and keep two cells off the domain's boundary");
		m_Lo[n] = discLines[n][m_I0[n]];
		m_Hi[n] = discLines[n][m_I1[n]];
		// each fine line: its coarse cell, and whether it is on a coarse line
		const unsigned int nfl = m_Fine->GetNumberOfLines(n);
		m_CellOf[n].assign(nfl, 0);
		m_OnLine[n].assign(nfl, false);
		unsigned int c = 0;
		for (unsigned int j=0; j<nfl; ++j)
		{
			double xf = m_Fine->GetDiscLine(n, j);
			while ((m_I0[n]+c+1<m_I1[n]) && (xf >= discLines[n][m_I0[n]+c+1] - 1e-9*fabs(m_Hi[n]-m_Lo[n])))
				++c;
			m_CellOf[n][j] = c;
			double xc = discLines[n][m_I0[n]+c];
			double tol = 1e-6*(discLines[n][m_I0[n]+c+1]-xc);
			if (fabs(xf-xc) < tol)
				m_OnLine[n][j] = true;
			else if ((j+1==nfl) && (fabs(xf-m_Hi[n]) < tol))
				m_OnLine[n][j] = true;
		}
		if (!m_OnLine[n].front() || !m_OnLine[n].back())
			throw std::logic_error("Operator_SubGrid: the fine lines miss the box");
		unsigned int on = 0;
		for (bool b : m_OnLine[n])
			on += b;
		if (on != m_I1[n]-m_I0[n]+1)
			throw std::logic_error("Operator_SubGrid: the fine lines miss a coarse line of the box");
	}
	return true;
}

bool Operator_SubGrid::InsideBox(const double start[3], const double stop[3]) const
{
	for (int n=0; n<3; ++n)
	{
		double lo = std::min(start[n], stop[n]), hi = std::max(start[n], stop[n]);
		if ((lo<m_Lo[n]) || (hi>m_Hi[n]))
			return false;
	}
	return true;
}

int Operator_SubGrid::CalcECOperator(DebugFlags debugFlags)
{
	// both grids at one timestep, the smaller of their own (or the one set)
	const double given = dT;
	m_Fine->SetTimestep(given);
	m_Fine->CalcECOperator(debugFlags);
	const double dtFine = m_Fine->GetTimestep();
	int ret = Operator::CalcECOperator(debugFlags);
	const double dtCoarse = dT;
	const double dt = std::min(dtFine, dtCoarse);
	if (fabs(dtFine - dt) > 1e-9*dt)
	{
		m_Fine->SetTimestep(dt);
		m_Fine->CalcECOperator(debugFlags);
	}
	if (fabs(dtCoarse - dt) > 1e-9*dt)
	{
		dT = dt;
		ret = Operator::CalcECOperator(debugFlags);
	}
	if (fabs(dT - m_Fine->GetTimestep()) > 1e-9*dT)
		throw std::logic_error("Operator_SubGrid: the two grids at different timesteps");
	BuildInterface();
	ZeroInside();
	return ret;
}

void Operator_SubGrid::ZeroInside()
{
	unsigned int pos[3];
	for (int n=0; n<3; ++n)
	{
		// voltages: the edges in the closed box, the surface ones included (set by the coupling)
		unsigned int lo[3], hi[3];
		for (int d=0; d<3; ++d)
		{
			lo[d] = m_I0[d];
			hi[d] = (d==n) ? m_I1[d]-1 : m_I1[d];
		}
		for (pos[0]=lo[0]; pos[0]<=hi[0]; ++pos[0])
			for (pos[1]=lo[1]; pos[1]<=hi[1]; ++pos[1])
				for (pos[2]=lo[2]; pos[2]<=hi[2]; ++pos[2])
				{
					SetVV(n, pos[0], pos[1], pos[2], 0);
					SetVI(n, pos[0], pos[1], pos[2], 0);
				}
		// currents strictly inside (those normal to the surface on it stay: they belong to the coarse grid)
		for (int d=0; d<3; ++d)
		{
			lo[d] = (d==n) ? m_I0[d]+1 : m_I0[d];
			hi[d] = m_I1[d]-1;
		}
		for (pos[0]=lo[0]; pos[0]<=hi[0]; ++pos[0])
			for (pos[1]=lo[1]; pos[1]<=hi[1]; ++pos[1])
				for (pos[2]=lo[2]; pos[2]<=hi[2]; ++pos[2])
				{
					SetII(n, pos[0], pos[1], pos[2], 0);
					SetIV(n, pos[0], pos[1], pos[2], 0);
				}
	}
}

namespace
{
inline double Overlap(double a0, double a1, double b0, double b1)
{
	return std::max(0.0, std::min(a1, b1) - std::max(a0, b0));
}
}

void Operator_SubGrid::SurfaceEdges(Operator* op, bool outside, std::vector<SubGrid_Interface::Edge>& edges, std::vector<SubGrid_Interface::Term>& terms,
									std::vector<double>& mass, std::vector<double>& cond, std::vector<bool>* metal) const
{
	// the box and the lines of op, in m (the materials are looked up in drawing units)
	const double unit = gridDelta;
	unsigned int nl[3];
	std::vector<double> x[3];
	unsigned int b0[3], b1[3];   // the box in the lines of op
	for (int d=0; d<3; ++d)
	{
		nl[d] = op->GetNumberOfLines(d);
		x[d].resize(nl[d]);
		for (unsigned int i=0; i<nl[d]; ++i)
			x[d][i] = op->GetDiscLine(d, i);
		if (outside)
		{
			b0[d] = m_I0[d];
			b1[d] = m_I1[d];
		}
		else
		{
			b0[d] = 0;
			b1[d] = nl[d]-1;
		}
	}
	const double* lo = m_Lo;
	const double* hi = m_Hi;
	double bb[6];
	for (int d=0; d<3; ++d)
	{
		bb[2*d] = x[d][b0[d] > 0 ? b0[d]-1 : 0];
		bb[2*d+1] = x[d][std::min(b1[d]+1, nl[d]-1)];
	}
	std::vector<CSPrimitives*> prims = CSX->GetPrimitivesByBoundBox(bb, true, CSProperties::MATERIAL);

	unsigned int pos[3];
	for (int a=0; a<3; ++a)
	{
		int b = (a+1)%3, c = (a+2)%3;
		for (pos[a]=b0[a]; pos[a]<b1[a]; ++pos[a])
			for (pos[b]=b0[b]; pos[b]<=b1[b]; ++pos[b])
				for (pos[c]=b0[c]; pos[c]<=b1[c]; ++pos[c])
				{
					bool onB = (pos[b]==b0[b]) || (pos[b]==b1[b]);
					bool onC = (pos[c]==b0[c]) || (pos[c]==b1[c]);
					if (!onB && !onC)
						continue;
					SubGrid_Interface::Edge e;
					e.n = a;
					for (int d=0; d<3; ++d)
						e.pos[d] = pos[d];
					double xa0 = x[a][pos[a]], xa1 = x[a][pos[a]+1];
					e.L = (xa1 - xa0)*unit;
					double xb = x[b][pos[b]], xc = x[c][pos[c]];
					double hbm = pos[b]>0 ? (xb - x[b][pos[b]-1])/2 : 0, hbp = pos[b]+1<nl[b] ? (x[b][pos[b]+1] - xb)/2 : 0;
					double hcm = pos[c]>0 ? (xc - x[c][pos[c]-1])/2 : 0, hcp = pos[c]+1<nl[c] ? (x[c][pos[c]+1] - xc)/2 : 0;
					e.st0 = terms.size();
					// the currents around it: curr[c] at b +- half (a line along c), curr[b] at c +- half (along b)
					struct Nb {int comp; int offDim; int runDim; double off; double r0, r1; int sign; int idxShift;};
					Nb nbs[4] = {
						{c, b, c, +hbp, xc-hcm, xc+hcp, +1, 0},
						{c, b, c, -hbm, xc-hcm, xc+hcp, -1, -1},
						{b, c, b, +hcp, xb-hbm, xb+hbp, -1, 0},
						{b, c, b, -hcm, xb-hbm, xb+hbp, +1, -1}};
					for (const Nb& q : nbs)
					{
						if (q.off==0)
							continue;   // no such current (the edge of op's domain)
						double offc = (q.offDim==b ? xb : xc) + q.off;
						double full = q.r1 - q.r0;
						double ins = 0;
						if ((offc>lo[q.offDim]) && (offc<hi[q.offDim]))
							ins = Overlap(q.r0, q.r1, lo[q.runDim], hi[q.runDim]);
						double part = outside ? full - ins : ins;
						if (part <= 1e-12*full)
							continue;
						SubGrid_Interface::Term t;
						t.n = q.comp;
						for (int d=0; d<3; ++d)
							t.pos[d] = pos[d];
						t.pos[q.offDim] = pos[q.offDim] + q.idxShift;
						double Lc = op->GetEdgeLength(q.comp, t.pos, true);   // the length the current is the integral over
						t.w = e.L * q.sign * part*unit / Lc;
						terms.push_back(t);
					}
					e.st1 = terms.size();
					edges.push_back(e);
					// its mass: the four quarters of its dual cell, on this side
					double m = 0, g = 0;
					double xam = 0.5*(xa0 + xa1);
					for (int sb=-1; sb<=1; sb+=2)
						for (int sc=-1; sc<=1; sc+=2)
						{
							double qb0 = sb>0 ? xb : xb-hbm, qb1 = sb>0 ? xb+hbp : xb;
							double qc0 = sc>0 ? xc : xc-hcm, qc1 = sc>0 ? xc+hcp : xc;
							double full = (qb1-qb0)*(qc1-qc0);
							if (full<=0)
								continue;
							double ins = Overlap(qb0, qb1, lo[b], hi[b]) * Overlap(qc0, qc1, lo[c], hi[c]);
							double part = outside ? full - ins : ins;
							if (part <= 1e-12*full)
								continue;
							double coord[3];
							coord[a] = xam;
							coord[b] = 0.5*(qb0+qb1);
							coord[c] = 0.5*(qc0+qc1);
							double eps = 1, kappa = 0;
							op->GetMaterials(a, coord, 0, 1, eps, kappa, prims, false);
							m += EPS0*eps * part*unit*unit * e.L;
							g += kappa * part*unit*unit * e.L;
						}
					mass.push_back(m);
					cond.push_back(g);
					if (metal)
						metal->push_back((op->GetVV(a, pos[0], pos[1], pos[2])==0) && (op->GetVI(a, pos[0], pos[1], pos[2])==0));
				}
	}
}

void Operator_SubGrid::BuildInterface()
{
	SubGrid_Interface& I = m_Iface;
	I = SubGrid_Interface();
	std::vector<double> mc, gc, mf, gf;
	std::vector<bool> fmetal, cmetal;
	SurfaceEdges(this, true, I.coarse, I.cterms, mc, gc, &cmetal);
	SurfaceEdges(m_Fine, false, I.fine, I.fterms, mf, gf, &fmetal);

	// One unknown per coarse surface edge, its E. The fine surface edges take it linearly interpolated across,
	// between the two nearest coarse lines on the surface, and constant along. Two other choices fail: an
	// unknown per fine line averaged onto the coarse edge maps the fine grid's static (gradient) fields onto
	// coarse fields with a curl, which ring on for ever as slow lossless oscillations; taking the fine line on
	// the coarse edge's own line instead reflects four times as much. The fine part of the mass is lumped
	// (row sums), which keeps the update one scalar per edge and only adds mass, so dt stays stable.
	std::map<uint64_t, uint32_t> cid;
	auto key = [](int n, const unsigned int* p) {return ((uint64_t)n<<60) | ((uint64_t)p[0]<<40) | ((uint64_t)p[1]<<20) | (uint64_t)p[2];};
	for (size_t k=0; k<I.coarse.size(); ++k)
		cid[key(I.coarse[k].n, I.coarse[k].pos)] = k;
	auto find = [&](int a, const unsigned int* cp) {
		auto it = cid.find(key(a, cp));
		if (it==cid.end())
			throw std::logic_error("Operator_SubGrid::BuildInterface: a fine surface edge without its coarse edges");
		return it->second;
	};
	const size_t nc = I.coarse.size(), nfe = I.fine.size();
	I.k0.resize(nfe);
	I.k1.resize(nfe);
	I.w0.resize(nfe);
	I.w1.resize(nfe);
	std::vector<double> mdof(mc), gdof(gc);
	for (size_t f=0; f<nfe; ++f)
	{
		const SubGrid_Interface::Edge& e = I.fine[f];
		int a = e.n;
		unsigned int cp[3];
		cp[a] = m_I0[a] + m_CellOf[a][e.pos[a]];
		int off = -1;   // the transverse direction it lies off a coarse line in (at most one: it is on the surface)
		for (int d : {(a+1)%3, (a+2)%3})
		{
			const unsigned int cell = m_CellOf[d][e.pos[d]];
			const bool on = m_OnLine[d][e.pos[d]];
			// on a coarse line: that line (the last fine line is the box's last coarse line)
			cp[d] = m_I0[d] + (on && (e.pos[d]+1==m_OnLine[d].size()) ? cell+1 : cell);
			if (!on)
			{
				if (off>=0)
					throw std::logic_error("Operator_SubGrid::BuildInterface: a fine surface edge off the surface");
				off = d;
			}
		}
		I.k0[f] = I.k1[f] = find(a, cp);
		I.w0[f] = 1;
		I.w1[f] = 0;
		if (off>=0)
		{
			// between lines cp and cp+1 in direction off, linear in the fine line's coordinate
			double x0 = GetDiscLine(off, cp[off]), x1 = GetDiscLine(off, cp[off]+1);
			double t = (m_Fine->GetDiscLine(off, e.pos[off]) - x0)/(x1 - x0);
			unsigned int cq[3] = {cp[0], cp[1], cp[2]};
			++cq[off];
			I.k1[f] = find(a, cq);
			I.w0[f] = 1-t;
			I.w1[f] = t;
		}
		if (fmetal[f])
			I.w0[f] = I.w1[f] = 0;   // held at 0
		mdof[I.k0[f]] += I.w0[f]*mf[f];
		mdof[I.k1[f]] += I.w1[f]*mf[f];
		gdof[I.k0[f]] += I.w0[f]*gf[f];
		gdof[I.k1[f]] += I.w1[f]*gf[f];
	}
	// e(n+1) = (m/dt+g/2)^-1 ((m/dt-g/2) e(n) + b); coarse edges in metal held at 0
	I.numPinned = 0;
	I.P.assign(nc, 0);
	I.Q.assign(nc, 0);
	for (size_t k=0; k<nc; ++k)
	{
		if (cmetal[k])
		{
			++I.numPinned;
			continue;
		}
		double A = mdof[k]/dT + gdof[k]/2;
		if (!(A>0))
			throw std::logic_error("Operator_SubGrid::BuildInterface: a surface edge without mass");
		I.P[k] = (mdof[k]/dT - gdof[k]/2)/A;
		I.Q[k] = 1/A;
	}
}

void Operator_SubGrid::ShowStat() const
{
	m_Fine->ShowStat();
	m_Fine->ShowExtStat();
	Operator::ShowStat();
	cout << "Refined box (" << m_r << "x" << (m_Coarsen ? ", the mesh coarsened outside" : "") << ")\t: " << m_Lo[0] << " - " << m_Hi[0] << ", " << m_Lo[1] << " - " << m_Hi[1] << ", "
		 << m_Lo[2] << " - " << m_Hi[2] << " (drawing units); " << m_Iface.coarse.size() << " coarse and " << m_Iface.fine.size()
		 << " fine surface edges, " << m_Iface.numPinned << " coarse surface edges in metal" << endl;
}
