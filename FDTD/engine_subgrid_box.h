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

#ifndef ENGINE_SUBGRID_BOX_H
#define ENGINE_SUBGRID_BOX_H

#include "engine_subgrid.h"
#include "operator_subgrid.h"

//! The coupling of a coarse grid and its refined box (Operator_SubGrid): after the voltage updates of both, the surface edges of both from the unknowns of the surface
/*!
  Three phases, the threads sharing each (Engine_ThreadPool::SyncSubGrids()): the circulations of each grid
  on its surface edges; the update of each unknown and its coarse edge; the fine edges from the unknowns.
  */
class SubGrid_Coupling_Box : public Engine_SubGridCoupling
{
public:
	SubGrid_Coupling_Box(Engine* base, Engine* sub, const Operator_SubGrid* op);
	virtual ~SubGrid_Coupling_Box();

	virtual void SyncVoltages();
	virtual void SyncCurrents() {}
	virtual void Interpolate() {}

	virtual unsigned int NumVoltagePhases() const {return 3;}
	virtual void SyncVoltagesPhase(unsigned int phase, unsigned int part, unsigned int numParts);

protected:
	Engine* m_Base;
	Engine* m_Sub;
	const SubGrid_Interface& m_I;
	std::vector<double> m_e;     //!< the unknowns of the surface: the E of each coarse surface edge
	std::vector<double> m_rhs;   //!< per coarse edge its circulation
	std::vector<double> m_bf;    //!< per fine edge its circulation
	//! per coarse edge the fine edges that hold some of it: entries m_fs[k] to m_fs[k+1]-1 of m_fl, m_fw
	std::vector<uint32_t> m_fs, m_fl;
	std::vector<double> m_fw;
	double m_SyncTime;           //!< OPENEMS_SUBGRID_TIME: the seconds in the coupling, at the end
	unsigned int m_Calls;
};

#endif // ENGINE_SUBGRID_BOX_H
