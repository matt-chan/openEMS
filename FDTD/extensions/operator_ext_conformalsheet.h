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

#ifndef OPERATOR_EXT_CONFORMALSHEET_H
#define OPERATOR_EXT_CONFORMALSHEET_H

#include "operator_extension.h"
#include <vector>
#include <cstdint>
#include <unordered_map>

class ContinuousStructure;
class CSProperties;
class Engine_Ext_ConformalSheet;

//! Conformal thin sheets (split cells): a curved zero-thickness conductor where it is, not staircased to the mesh planes
/*!
  A conducting sheet with the attribute Conformal="1", drawn as triangles (polyhedron
  primitives; an open surface). The sheet splits the edges and faces it crosses in two parts,
  one on each side, and each part is its own unknown, so that the fields on the two sides do
  not mix:

  - a cut edge: a voltage per part, the integral of E over that part (C and G divided by its
    fraction of the edge); a part under OPENEMS_CONFORMAL_EMIN (0.02) of the edge is PEC,
  - a cut face: a current per part, Faraday's law around that part: the edge parts on its side
    (the sheet adds nothing, tangential E is zero on it); L and R times its area fraction,
    at least OPENEMS_CONFORMAL_AMIN (0.2), which bounds the timestep. The curve of the sheet
    across a face is taken as the straight line between its crossings of the face's edges,
  - a face the sheet enters but does not split (at the sheet's border) keeps one current, with
    both parts of a cut edge in its loop,
  - an edge whose middle lies on the sheet is PEC (a sheet on a mesh plane).

  The first part of an element (the one at its first node) lives in the engine's field, the
  second in the engine extension. The engine leaves the elements with a changed update alone
  (their coefficients 0); the engine extension updates them.   its loss is the surface resistance 1/(sigma*min(delta, thickness)) at the frequency given (the
  centre of the excitation), in series with each face part, for the current along the sheet.

  The primitives are taken out of the CSX, so no other part of openEMS sees them. The timestep:
  the one of the mesh or, if shorter, 0.85 (OPENEMS_CONFORMAL_DTSAFETY) of the stability limit
  of the cut cells, by power iteration. Cartesian meshes only; no other extension (lumped
  element, excitation, other sheet) on the cut elements.
  */
class Operator_Ext_ConformalSheet : public Operator_Extension
{
	friend class Engine_Ext_ConformalSheet;
	friend class GPU_Ext_ConformalSheet;
public:
	//! Takes the triangles of the conformal sheets of the CSX of \a op out of it
	Operator_Ext_ConformalSheet(Operator* op, double freq);
	Operator_Ext_ConformalSheet(Operator* op, const Operator_Ext_ConformalSheet* other);
	//! The same sheets on the mesh of \a op (a sub-grid's)
	//! The same sheets on another operator (a refined box): the triangles are copied, the constructor took the primitives out of the CSX
	virtual Operator_Extension* Clone(Operator* op) {return new Operator_Ext_ConformalSheet(op, this);}

	//! Whether \a prop is a conformal sheet
	static bool IsConformalSheet(CSProperties* prop);
	static bool HasConformalSheet(ContinuousStructure* CSX);

	virtual bool BuildECExtension(double& dT);
	virtual bool BuildExtension();
	virtual Engine_Extension* CreateEngineExtention();

	virtual std::string GetExtensionName() const {return std::string("Conformal Sheet Extension");}
	virtual void ShowStat(std::ostream &ostr) const;

	//! A field value the updates read: in the engine (n, x, y, z), or the extension's own (ghost)
	struct Ref
	{
		int32_t ghost;     //!< >= 0: the extension's unknown; -1: the engine's at n, pos
		uint8_t n;
		unsigned int pos[3];
	};
	//! An unknown with a changed update: new = self*old + curl*sum(sign*read)
	struct Unknown
	{
		Ref at;
		float self, curl;
		double ec0, ec1;      //!< C, G (a voltage) or L, R (a current), of its part
		std::vector<std::pair<Ref, int8_t>> row;
	};

protected:
	double m_Freq;   //!< the frequency of the surface resistance
	//! Rs: the surface resistance of its sheet at the frequency; plane: the axis of the mesh plane it lies on (line: which), -1 in general position
	struct Tri {double p[3][3]; double nrm[3]; double bb[6]; double Rs; int plane; unsigned int line;};
	std::vector<Tri> m_Tri;

	// the cut elements, by their key (n, pos)
	struct Cut {double t; bool pecLo, pecHi; uint32_t tri; double fLo, fHi;};   //!< fLo, fHi: the free length of each part (off any sheet in the edge's line)   //!< an edge: the crossing at t of its length; parts too short are PEC
	std::unordered_map<uint64_t, Cut> m_CutEdges;
	std::vector<uint64_t> m_PECEdges;            //!< edges on a sheet
	std::vector<uint32_t> m_PECTri;              //!< and a triangle they lie on
	std::unordered_map<uint64_t, double> m_PartEdges;   //!< edges partly on a sheet (in its plane): their free part
	std::unordered_map<uint64_t, uint32_t> m_PartTri;
	std::unordered_map<uint64_t, double> m_PartFaces;   //!< faces partly on a sheet (in its plane): their free area
	std::unordered_map<uint64_t, double> m_EdgeK, m_FaceK;   //!< near a sheet's border: C (an edge), L (a face) times this, from the field at the border
	std::unordered_map<uint64_t, double> m_EdgeLoss;   //!< faces with an edge on a sheet: the sheet's resistance in their loop
	struct Split {uint8_t inA[4]; double area[2]; double Rloss;};   //!< inA per corner: in part A; Rloss: the sheet's resistance in the loop of each part   //!< a face: its corners (p, p+nP, p+nPP, p+nP+nPP) in part A, the area fractions of A and B
	std::unordered_map<uint64_t, Split> m_SplitFaces;

	std::vector<Unknown> m_Volt, m_Curr;   //!< the unknowns of the engine extension
	unsigned int m_numGhost[2] = {0, 0};
	size_t m_numClamped = 0, m_numPECParts = 0, m_numMulti = 0, m_numSnapped = 0, m_numMoved = 0, m_numBorder = 0;
	double m_EMin = 0.02, m_AMin = 0.2;
	double m_dT0 = 0, m_dTPower = 0;

	uint64_t Key(int n, const unsigned int pos[3]) const;
	void FromKey(uint64_t key, int& n, unsigned int pos[3]) const;
	bool FindCuts();
	void BorderFactors(const std::vector<double>* L);
	void BuildUnknowns();
	double MaxEigenvalue() const;
};

#endif // OPERATOR_EXT_CONFORMALSHEET_H
