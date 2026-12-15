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

#include "engine_ext_conformalsheet.h"
#include "FDTD/engine.h"

Engine_Ext_ConformalSheet::Engine_Ext_ConformalSheet(Operator_Ext_ConformalSheet* op_ext) : Engine_Extension(op_ext), m_Op_Sheet(op_ext)
{
	m_GhostV.assign(op_ext->m_numGhost[0], 0);
	m_GhostI.assign(op_ext->m_numGhost[1], 0);
	m_Old.assign(std::max(op_ext->m_Volt.size(), op_ext->m_Curr.size()), 0);
}

FDTD_FLOAT Engine_Ext_ConformalSheet::Read(const Operator_Ext_ConformalSheet::Ref& r, bool curr) const
{
	if (r.ghost>=0)
		return curr ? m_GhostI[r.ghost] : m_GhostV[r.ghost];
	return curr ? m_Eng->GetCurr(r.n, r.pos) : m_Eng->GetVolt(r.n, r.pos);
}

void Engine_Ext_ConformalSheet::Pre(bool curr)
{
	const std::vector<Operator_Ext_ConformalSheet::Unknown>& U = curr ? m_Op_Sheet->m_Curr : m_Op_Sheet->m_Volt;
	for (size_t i=0; i<U.size(); ++i)
		if (U[i].at.ghost<0)
			m_Old[i] = Read(U[i].at, curr);
}

void Engine_Ext_ConformalSheet::Post(bool curr)
{
	// a voltage reads currents and a current voltages: none of these reads a value written here
	const std::vector<Operator_Ext_ConformalSheet::Unknown>& U = curr ? m_Op_Sheet->m_Curr : m_Op_Sheet->m_Volt;
	for (size_t i=0; i<U.size(); ++i)
	{
		const Operator_Ext_ConformalSheet::Unknown& u = U[i];
		double sum = 0;
		for (const auto& e : u.row)
			sum += e.second*Read(e.first, !curr);
		const FDTD_FLOAT old = (u.at.ghost<0) ? m_Old[i] : Read(u.at, curr);
		const FDTD_FLOAT v = u.self*old + u.curl*(FDTD_FLOAT)sum;
		if (u.at.ghost>=0)
			(curr ? m_GhostI : m_GhostV)[u.at.ghost] = v;
		else if (curr)
			m_Eng->SetCurr(u.at.n, u.at.pos, v);
		else
			m_Eng->SetVolt(u.at.n, u.at.pos, v);
	}
}

void Engine_Ext_ConformalSheet::DoPreVoltageUpdates() {Pre(false);}
void Engine_Ext_ConformalSheet::DoPostVoltageUpdates() {Post(false);}
void Engine_Ext_ConformalSheet::DoPreCurrentUpdates() {Pre(true);}
void Engine_Ext_ConformalSheet::DoPostCurrentUpdates() {Post(true);}
