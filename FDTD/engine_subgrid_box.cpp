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

#include "engine_subgrid_box.h"
#include "engine.h"

#include <cstdlib>
#include <chrono>
#include <iostream>

SubGrid_Coupling_Box::SubGrid_Coupling_Box(Engine* base, Engine* sub, const Operator_SubGrid* op) : m_I(op->GetInterface())
{
	m_Base = base;
	m_Sub = sub;
	const size_t nc = m_I.coarse.size(), nf = m_I.fine.size();
	m_e.assign(nc, 0);
	m_rhs.assign(nc, 0);
	m_bf.assign(nf, 0);
	// T^T as lists per coarse edge
	m_fs.assign(nc+1, 0);
	for (size_t f=0; f<nf; ++f)
	{
		++m_fs[m_I.k0[f]+1];
		if (m_I.w1[f]!=0)
			++m_fs[m_I.k1[f]+1];
	}
	for (size_t k=0; k<nc; ++k)
		m_fs[k+1] += m_fs[k];
	m_fl.resize(m_fs[nc]);
	m_fw.resize(m_fs[nc]);
	std::vector<uint32_t> fill(m_fs.begin(), m_fs.end()-1);
	for (size_t f=0; f<nf; ++f)
	{
		m_fl[fill[m_I.k0[f]]] = f;
		m_fw[fill[m_I.k0[f]]++] = m_I.w0[f];
		if (m_I.w1[f]!=0)
		{
			m_fl[fill[m_I.k1[f]]] = f;
			m_fw[fill[m_I.k1[f]]++] = m_I.w1[f];
		}
	}
	m_SyncTime = 0;
	m_Calls = 0;
}

SubGrid_Coupling_Box::~SubGrid_Coupling_Box()
{
	if (getenv("OPENEMS_SUBGRID_TIME") && m_Calls)
		std::cerr << "subgrid: " << m_Calls << " surface updates, " << m_SyncTime << " s on thread 0 (" << 1e6*m_SyncTime/m_Calls << " us each)" << std::endl;
}

void SubGrid_Coupling_Box::SyncVoltages()
{
	for (unsigned int p=0; p<NumVoltagePhases(); ++p)
		SyncVoltagesPhase(p, 0, 1);
}

void SubGrid_Coupling_Box::SyncVoltagesPhase(unsigned int phase, unsigned int part, unsigned int numParts)
{
	static const bool timed = getenv("OPENEMS_SUBGRID_TIME")!=NULL;
	std::chrono::steady_clock::time_point t0;
	if (timed && (part==0))
		t0 = std::chrono::steady_clock::now();
	const size_t nc = m_I.coarse.size(), nf = m_I.fine.size();
	auto range = [&](size_t n, size_t& i0, size_t& i1) {
		i0 = n*part/numParts;
		i1 = n*(part+1)/numParts;
	};
	size_t i0, i1;
	if (phase==0)
	{
		// the circulations of the magnetic field on each grid's surface edges
		range(nc, i0, i1);
		for (size_t k=i0; k<i1; ++k)
		{
			const SubGrid_Interface::Edge& e = m_I.coarse[k];
			double b = 0;
			for (uint32_t t=e.st0; t<e.st1; ++t)
			{
				const SubGrid_Interface::Term& q = m_I.cterms[t];
				b += q.w * m_Base->GetCurr(q.n, q.pos);
			}
			m_rhs[k] = b;
		}
		range(nf, i0, i1);
		for (size_t f=i0; f<i1; ++f)
		{
			const SubGrid_Interface::Edge& e = m_I.fine[f];
			double b = 0;
			for (uint32_t t=e.st0; t<e.st1; ++t)
			{
				const SubGrid_Interface::Term& q = m_I.fterms[t];
				b += q.w * m_Sub->GetCurr(q.n, q.pos);
			}
			m_bf[f] = b;
		}
	}
	else if (phase==1)
	{
		// the unknowns (b_c + T^T b_f) and the coarse edges
		range(nc, i0, i1);
		for (size_t k=i0; k<i1; ++k)
		{
			double b = m_rhs[k];
			for (uint32_t j=m_fs[k]; j<m_fs[k+1]; ++j)
				b += m_fw[j]*m_bf[m_fl[j]];
			m_e[k] = m_I.P[k]*m_e[k] + m_I.Q[k]*b;
			const SubGrid_Interface::Edge& ce = m_I.coarse[k];
			m_Base->SetVolt(ce.n, ce.pos, m_e[k]*ce.L);
		}
	}
	else
	{
		// the fine edges: T e
		range(nf, i0, i1);
		for (size_t f=i0; f<i1; ++f)
		{
			const SubGrid_Interface::Edge& fe = m_I.fine[f];
			m_Sub->SetVolt(fe.n, fe.pos, (m_I.w0[f]*m_e[m_I.k0[f]] + m_I.w1[f]*m_e[m_I.k1[f]])*fe.L);
		}
		if (part==0)
			++m_Calls;
	}
	if (timed && (part==0))
		m_SyncTime += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
}
