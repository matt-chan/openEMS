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

#ifndef OPERATOR_EXT_CONFORMAL_H
#define OPERATOR_EXT_CONFORMAL_H

#include "operator_extension.h"
#include <vector>
#include <cstdint>

class CSProperties;
class ContinuousStructure;

//! Conformal metal (Dey-Mittra): the metal of a cell where it is, not staircased to the edges
/*!
  A metal property with the attribute Conformal="1" (or every metal with the environment
  variable OPENEMS_CONFORMAL=1) cuts its cells instead of filling or emptying them by the centre
  of an edge. Faraday's law of a cell face runs over the free part of the face only:

  - an edge partly in the metal holds the voltage of its free length f*l: its capacitance and
    conductance divided by the free fraction f (Ampere's law of the field unchanged),
  - a face partly in the metal has the free area a*A: the inductance and resistance of the
    current through it times a.

  Only circuit values change (before the timestep is computed, which sees them), so every engine
  runs it as is. An edge with less than OPENEMS_CONFORMAL_EMIN (0.02) free is PEC; a face with
  less than OPENEMS_CONFORMAL_AMIN (0.2) free keeps that fraction, which bounds the timestep.
  The timestep is the one of the mesh or, if shorter, 0.85 (OPENEMS_CONFORMAL_DTSAFETY) of the
  stability limit of the cut cells, found by power iteration over them (within 2 lines) (OPENEMS_CONFORMAL_DT=rennings:
  the Rennings estimate of the changed circuit values instead, shorter).
  Cartesian meshes only.
  */
class Operator_Ext_Conformal : public Operator_Extension
{
public:
	Operator_Ext_Conformal(Operator* op);
	//! The same metal on the mesh of \a op (a sub-grid's)
	virtual Operator_Extension* Clone(Operator* op) {return new Operator_Ext_Conformal(op);}

	//! Whether \a prop is a metal this extension treats (Conformal attribute or OPENEMS_CONFORMAL)
	static bool IsConformal(CSProperties* prop);
	//! Whether \a CSX has a conformal metal
	static bool HasConformal(ContinuousStructure* CSX);

	virtual bool BuildECExtension(double& dT);
	virtual bool BuildExtension();

	virtual std::string GetExtensionName() const {return std::string("Conformal Metal Extension");}
	virtual void ShowStat(std::ostream &ostr) const;

protected:
	struct Edge {unsigned int pos[3]; float frac; uint8_t n;};
	std::vector<Edge> m_PEC;           //!< edges to set PEC once the coefficients exist
	struct Pos {unsigned int p[3];};
	std::vector<Pos> m_Cut;            //!< the nodes of the changed edges and faces
	size_t m_numEdges[2] = {0, 0};     //!< partial edges, partial faces
	size_t m_numClamped = 0;           //!< faces with the minimum fraction
	double m_EMin = 0.02, m_AMin = 0.2;
	unsigned int m_FaceSamples = 8;    //!< lines across a face (each, as an edge: 9 points and the crossings by bisection)
	double m_dT0 = 0, m_dTPower = 0;   //!< the timestep of the mesh, the one of the cut cells (power iteration)
	//! the largest eigenvalue of the circuit's update on the edges in [lo, hi] (squared highest angular frequency)
	double MaxEigenvalue(const unsigned int lo[3], const unsigned int hi[3]) const;
};

#endif // OPERATOR_EXT_CONFORMAL_H
