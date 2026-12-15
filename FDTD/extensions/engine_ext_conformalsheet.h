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

#ifndef ENGINE_EXT_CONFORMALSHEET_H
#define ENGINE_EXT_CONFORMALSHEET_H

#include "engine_extension.h"
#include "FDTD/engine.h"
#include "operator_ext_conformalsheet.h"
#include <vector>

//! The updates of the elements a conformal sheet cuts, see Operator_Ext_ConformalSheet
/*!
  The engine's update leaves them at 0 (their coefficients are 0): the pre hook keeps their
  values, the post hook writes the new ones, and keeps those of the second parts (ghosts).
  */
class Engine_Ext_ConformalSheet : public Engine_Extension
{
public:
	Engine_Ext_ConformalSheet(Operator_Ext_ConformalSheet* op_ext);

	virtual void DoPreVoltageUpdates();
	virtual void DoPostVoltageUpdates();
	virtual void DoPreCurrentUpdates();
	virtual void DoPostCurrentUpdates();

protected:
	Operator_Ext_ConformalSheet* m_Op_Sheet;
	std::vector<FDTD_FLOAT> m_GhostV, m_GhostI;   //!< the second parts
	std::vector<FDTD_FLOAT> m_Old;                //!< the old values of the unknowns in the engine
	FDTD_FLOAT Read(const Operator_Ext_ConformalSheet::Ref& r, bool curr) const;
	void Pre(bool curr);
	void Post(bool curr);
};

#endif // ENGINE_EXT_CONFORMALSHEET_H
