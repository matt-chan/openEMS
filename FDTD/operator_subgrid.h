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

#ifndef OPERATOR_SUBGRID_H
#define OPERATOR_SUBGRID_H

#include "operator.h"

#include <vector>
#include <cstdint>

//! The coupling of a coarse grid and a refined box, built by Operator_SubGrid, stepped by SubGrid_Coupling_Box
/*!
  The tangential electric field on the surface of the box is one set of unknowns e, one per coarse
  surface edge. A coarse surface edge holds its own; a fine one holds T e, linear across between the two
  nearest coarse lines on the surface and constant along. The update

    (M_c + T^T M_f T) de/dt + (G_c + T^T G_f T) e = b_c + T^T b_f

  has M the capacitance of each edge's dual cell on its own side of the surface (G its conductance) and b
  the circulation of the magnetic field of that side, clipped to it: the scheme is the transpose pair of
  curls of one grid, so it is stable up to the CFL limit of the fine grid, the edges and corners of the
  box included (after Bekmambetova, Zhang, Triverio, IEEE TAP 66(12), 2018). The interpolation keeps the
  static (gradient) fields of the fine grid static on the coarse one. T^T M_f T is lumped to its row sums,
  so each edge updates on its own.
  */
struct SubGrid_Interface
{
	struct Edge
	{
		uint8_t n;            //!< direction
		uint32_t pos[3];
		double L;             //!< length (m)
		uint32_t st0, st1;    //!< its stencil: entries st0 to st1-1
	};
	struct Term
	{
		uint8_t n;            //!< the current's direction
		uint32_t pos[3];
		double w;             //!< L * sign * the part of the current's line on this side / its length
	};
	std::vector<Edge> coarse, fine;
	std::vector<Term> cterms, fterms;
	//! per fine edge: its E is w0 e[k0] + w1 e[k1], linear across between the two nearest coarse lines (w = 0 in metal)
	std::vector<uint32_t> k0, k1;
	std::vector<double> w0, w1;
	std::vector<double> P, Q;       //!< per coarse edge: e(n+1) = P e(n) + Q b
	unsigned int numPinned;         //!< coarse surface edges in metal, held at 0
};

//! A Cartesian operator with a refined box: a fine operator of its own, coupled on the box surface (SubGrid_Interface)
class Operator_SubGrid : public Operator
{
	friend class SubGrid_Coupling_Box;
public:
	//! \a box: x0, x1, y0, y1, z0, z1 in drawing units, moved to the nearest mesh lines. Without \a coarsen the
	//! mesh is the coarse one and each of its cells in the box is split in \a r; with it the mesh is the fine
	//! one, kept in the box, and the coarse mesh keeps about every \a r th of its lines across the box.
	static Operator_SubGrid* New(const double box[6], unsigned int r, bool coarsen = false, unsigned int numThreads = 0);
	virtual ~Operator_SubGrid();

	virtual void SetEngineType(Engine_Types::EngineType type);
	virtual Engine* CreateEngine();

	virtual bool SetGeometryCSX(ContinuousStructure* geo);
	virtual int CalcECOperator(DebugFlags debugFlags = None);
	virtual double GetNumberCells() const;
	virtual void SetBoundaryCondition(int* BCs);
	virtual void SetExcitationSignal(Excitation* exc);
	virtual void AddExtension(Operator_Extension* op_ext);
	virtual void ShowStat() const;

	Operator* GetFineOperator() const {return m_Fine;}
	//! Whether the box \a start - \a stop (drawing units) is inside the refined box
	bool InsideBox(const double start[3], const double stop[3]) const;
	const SubGrid_Interface& GetInterface() const {return m_Iface;}

protected:
	Operator_SubGrid(const double box[6], unsigned int r, bool coarsen);
	virtual void Init();
	virtual void Delete();

	//! Zero the coefficients of the coarse fields inside the box (the surface edges are set by the coupling)
	void ZeroInside();
	void BuildInterface();
	//! The edges of \a op on the box surface, their stencils and masses (\a outside: the coarse side)
	void SurfaceEdges(Operator* op, bool outside, std::vector<SubGrid_Interface::Edge>& edges, std::vector<SubGrid_Interface::Term>& terms,
					  std::vector<double>& mass, std::vector<double>& cond, std::vector<bool>* metal) const;

	double m_BoxIn[6];
	unsigned int m_r;
	bool m_Coarsen;
	//! per direction and fine line of the box: the coarse cell it lies in (from the box's first line), and whether it is a coarse line
	std::vector<unsigned int> m_CellOf[3];
	std::vector<bool> m_OnLine[3];
	unsigned int m_I0[3], m_I1[3];   //!< the box in coarse lines
	double m_Lo[3], m_Hi[3];         //!< the box (drawing units)
	Operator* m_Fine;
	SubGrid_Interface m_Iface;
};

#endif // OPERATOR_SUBGRID_H
