/*
*	Copyright (C) 2012 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "operator_ext_conductingsheet.h"
#include "tools/arraylib/array_nijk.h"
#include "tools/constants.h"
#include "cond_sheet_parameter.h"

#include "CSPropConductingSheet.h"
#include "FDTD/operator_cylinder.h"

#include <algorithm>
#include <map>
#include <set>
#include "tools/useful.h"

using std::cerr;
using std::endl;

Operator_Ext_ConductingSheet::Operator_Ext_ConductingSheet(Operator* op, double f_max) : Operator_Ext_LorentzMaterial(op)
{
	m_f_max = f_max;
}

Operator_Ext_ConductingSheet::Operator_Ext_ConductingSheet(Operator* op, Operator_Ext_ConductingSheet* op_ext) : Operator_Ext_LorentzMaterial(op, op_ext)
{
	m_f_max = op_ext->m_f_max;
}

Operator_Extension* Operator_Ext_ConductingSheet::Clone(Operator* op)
{
	return new Operator_Ext_ConductingSheet(op, this);
}

bool Operator_Ext_ConductingSheet::BuildExtension()
{
	double dT = m_Op->GetTimestep();
	unsigned int pos[] = {0,0,0};
	double coord[3];
	unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true),m_Op->GetNumberOfLines(1,true),m_Op->GetNumberOfLines(2,true)};

	m_Order = 0;
	std::vector<unsigned int> v_pos[3];
	ArrayLib::ArrayNIJK<int8_t> tanDir("tanDir", numLines);
	ArrayLib::ArrayNIJK<float> Conductivity("Conductivity", numLines);
	ArrayLib::ArrayNIJK<float> Thickness("Thickness", numLines);

	// fallbacks to PEC, reported once each after the scan instead of once per edge
	std::set<unsigned int> notPlanar;  // primitive IDs
	std::set<unsigned int> zeroValue;  // property IDs

	// Every edge starts deactivated; only edges inside a conducting sheet are set below. A node can only be inside a sheet if a sheet
	// primitive is among the candidates of its (x,y) column, so columns without one are skipped, and in Cartesian meshes the z scan
	// of a column is limited to the z extent of its sheet primitives (with a margin of two lines).
	std::fill_n(&tanDir(0,0,0,0), (size_t)3*numLines[0]*numLines[1]*numLines[2], (int8_t)-1);
	std::fill_n(&Conductivity(0,0,0,0), (size_t)3*numLines[0]*numLines[1]*numLines[2], 0.0f);
	std::fill_n(&Thickness(0,0,0,0), (size_t)3*numLines[0]*numLines[1]*numLines[2], 0.0f);
	const bool cartesian = (dynamic_cast<Operator_Cylinder*>(m_Op) == NULL);
	// The bound box, dimension and z extent of each sheet primitive, found here and not on the threads: CSXCAD's GetBoundBox()
	// rewrites the primitive's dimension and bound box while it runs, so it must not run while other threads read them
	struct ZExtent { bool known; double zMin, zMax; double box[6]; int dim; };
	std::map<CSPrimitives*, ZExtent> sheetZ;
	for (CSProperties* prop : m_Op->GetGeometryCSX()->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
		for (CSPrimitives* prim : prop->GetAllPrimitives())
		{
			ZExtent z = {false, 0, 0, {0,0,0,0,0,0}, 0};
			if (prim->GetBoundBox(z.box) && (prim->GetBoundBoxCoordSystem() == CARTESIAN))
			{
				z.known = true;
				z.zMin = std::min(z.box[4], z.box[5]);
				z.zMax = std::max(z.box[4], z.box[5]);
			}
			z.dim = prim->GetDimension();
			sheetZ[prim] = z;
		}
	std::vector<double> zLines(numLines[2]);
	for (unsigned int k=0; k<numLines[2]; ++k)
		zLines[k] = m_Op->GetDiscLine(2, k);

	// The x lines on the build threads, as they get done (the lookups cost unevenly): each line keeps its sheet edges, its PEC
	// fallbacks and its counts, joined below in line order, so the edges are in the order of the serial scan.
	struct LineResult
	{
		std::vector<unsigned int> pos[3];
		unsigned int nrPEC[3] = {0,0,0};
		std::set<unsigned int> notPlanar, zeroValue;
		std::set<CSPrimitives*> used;   // marked used after the threads
		bool failed = false;
	};
	std::vector<LineResult> lineRes(numLines[0]);
	ParallelForEach(numLines[0], m_Op->GetBuildThreads(), [&](unsigned int, size_t x) {
	LineResult& R = lineRes[x];
	unsigned int pos[3] = {(unsigned int)x, 0, 0};
	double coord[3];
	int nP, nPP;
	bool b_pos_on;
	bool disable_pos;
	CSPrimitives* cs_sheet = NULL;
	{
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			std::vector<CSPrimitives*> vPrims = m_Op->GetPrimitivesBoundBox(
				pos[0], pos[1], -1,
				(CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL)
			);

			bool anySheet = false;
			bool zKnown = cartesian;
			double zMin = 0, zMax = 0;
			for (CSPrimitives* prim : vPrims)
			{
				if (dynamic_cast<CSPropConductingSheet*>(prim->GetProperty()) == NULL)
					continue;
				auto it = sheetZ.find(prim);
				if ((it == sheetZ.end()) || !it->second.known)
					zKnown = false;
				else if (!anySheet)
				{
					zMin = it->second.zMin;
					zMax = it->second.zMax;
				}
				else
				{
					zMin = std::min(zMin, it->second.zMin);
					zMax = std::max(zMax, it->second.zMax);
				}
				anySheet = true;
			}
			if (!anySheet)
				continue;
			unsigned int zStart = 0, zStop = numLines[2]-1;
			if (zKnown)
			{
				long lo = (long)(std::lower_bound(zLines.begin(), zLines.end(), zMin) - zLines.begin()) - 2;
				long hi = (long)(std::upper_bound(zLines.begin(), zLines.end(), zMax) - zLines.begin()) + 1;
				zStart = (unsigned int)std::max(0L, lo);
				zStop = (unsigned int)std::min((long)numLines[2]-1, hi);
			}

			for (pos[2]=zStart; pos[2]<=zStop; ++pos[2])
			{
				b_pos_on = false;
				disable_pos = false;
				// disable conducting sheet model inside the boundary conditions, especially inside a pml
				for (int m=0;m<3;++m)
					if ((pos[m]<=(unsigned int)m_Op->GetBCSize(2*m)) || (pos[m]>=(numLines[m]-m_Op->GetBCSize(2*m+1)-1)))
						disable_pos = true;

				for (int n=0; n<3; ++n)
				{
					nP = (n+1)%3;
					nPP = (n+2)%3;

					tanDir(n, pos[0], pos[1], pos[2]) = -1; //deactivate by default
					Conductivity(n, pos[0], pos[1], pos[2]) = 0; //deactivate by default
					Thickness(n, pos[0], pos[1], pos[2]) = 0; //deactivate by default

					if (m_Op->GetYeeCoords(n,pos,coord,false)==false)
						continue;

					// Ez at r==0 not supported --> set to PEC
					if (m_CC_R0_included && (n==2) && (pos[0]==0))
						disable_pos = true;

//					CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord,(CSProperties::PropertyType)(CSProperties::METAL | CSProperties::MATERIAL), false, &cs_sheet);
					CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, false, &cs_sheet);
					CSPropConductingSheet* cs_prop = dynamic_cast<CSPropConductingSheet*>(prop);
					if (cs_prop)
					{
						auto sheet = sheetZ.find(cs_sheet);
						if ((cs_sheet==NULL) || (sheet==sheetZ.end()))
						{
							R.failed = true; //sanity check, this should never happen
							return;
						}
						if (sheet->second.dim!=2)
						{
							R.notPlanar.insert(cs_sheet->GetID());
							m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
							m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
							++R.nrPEC[n];
							continue;
						}
						R.used.insert(cs_sheet);

						if (disable_pos)
						{
							m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
							m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
							++R.nrPEC[n];
							continue;
						}

						Conductivity(n, pos[0], pos[1], pos[2]) = cs_prop->GetConductivity();
						Thickness(n, pos[0], pos[1], pos[2]) = cs_prop->GetThickness();

						if ((Conductivity(n, pos[0], pos[1], pos[2])<=0) || (Thickness(n, pos[0], pos[1], pos[2])<=0))
						{
							R.zeroValue.insert(cs_prop->GetID());
							m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
							m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
							++R.nrPEC[n];
							continue;
						}

						const double* box = sheet->second.box;
						if (box[2*nP]!=box[2*nP+1])
							tanDir(n, pos[0], pos[1], pos[2]) = nP;
						if (box[2*nPP]!=box[2*nPP+1])
							tanDir(n, pos[0], pos[1], pos[2]) = nPP;
						b_pos_on = true;
					}
				}
				if (b_pos_on)
				{
					for (int n=0; n<3; ++n)
						R.pos[n].push_back(pos[n]);
				}
			}
		}
	}
	});
	for (LineResult& R : lineRes)
	{
		if (R.failed)
			return false;
		for (int n=0; n<3; ++n)
		{
			v_pos[n].insert(v_pos[n].end(), R.pos[n].begin(), R.pos[n].end());
			m_Op->m_Nr_PEC[n] += R.nrPEC[n];
		}
		notPlanar.insert(R.notPlanar.begin(), R.notPlanar.end());
		for (CSPrimitives* prim : R.used)
			prim->SetPrimitiveUsed(true);
		zeroValue.insert(R.zeroValue.begin(), R.zeroValue.end());
	}

	for (unsigned int id : notPlanar)
		cerr << "Operator_Ext_ConductingSheet::BuildExtension: A conducting sheet primitive (ID: " << id << ") with dimension: " << m_Op->GetGeometryCSX()->GetPrimitiveByID(id)->GetDimension() << " found, fallback to PEC!" << endl;
	for (unsigned int id : zeroValue)
		cerr << "Operator_Ext_ConductingSheet::BuildExtension: Warning: Zero conductivity or thickness in conducting sheet \"" << m_Op->GetGeometryCSX()->GetProperty(id)->GetName() << "\"... fallback to PEC!" << endl;

	size_t numCS = v_pos[0].size();
	if (numCS==0)
		return false;

	m_LM_Count.push_back(numCS);
	m_LM_Count.push_back(numCS);

	m_Order	= 2;
	m_volt_ADE_On = new bool[m_Order];
	m_volt_ADE_On[0] = m_volt_ADE_On[1]=true;
	m_curr_ADE_On = new bool[m_Order];
	m_curr_ADE_On[0] = m_curr_ADE_On[1]=false;

	m_volt_Lor_ADE_On = new bool[m_Order];
	m_volt_Lor_ADE_On[0] = m_volt_Lor_ADE_On[1]=false;
	m_curr_Lor_ADE_On = new bool[m_Order];
	m_curr_Lor_ADE_On[0] = m_curr_Lor_ADE_On[1]=false;

	m_LM_pos = new unsigned int**[m_Order];
	m_LM_pos[0] = new unsigned int*[3];
	m_LM_pos[1] = new unsigned int*[3];

	v_int_ADE = new FDTD_FLOAT**[m_Order];
	v_ext_ADE = new FDTD_FLOAT**[m_Order];

	v_int_ADE[0] = new FDTD_FLOAT*[3];
	v_ext_ADE[0] = new FDTD_FLOAT*[3];
	v_int_ADE[1] = new FDTD_FLOAT*[3];
	v_ext_ADE[1] = new FDTD_FLOAT*[3];

	for (int n=0; n<3; ++n)
	{
		m_LM_pos[0][n] = new unsigned int[numCS];
		m_LM_pos[1][n] = new unsigned int[numCS];
		for (size_t i=0; i<numCS; ++i)
		{
			m_LM_pos[0][n][i] = v_pos[n].at(i);
			m_LM_pos[1][n][i] = v_pos[n].at(i);
		}
		v_int_ADE[0][n]  = new FDTD_FLOAT[numCS];
		v_int_ADE[1][n]  = new FDTD_FLOAT[numCS];
		v_ext_ADE[0][n]  = new FDTD_FLOAT[numCS];
		v_ext_ADE[1][n]  = new FDTD_FLOAT[numCS];
	}

	float w_stop = m_f_max*2*PI;
	float Omega_max=0;
	float G,L1,L2,R1,R2,Lmin;
	float G0, w0;
	float wtl; //width to length factor
	float factor=1;
	int t_dir=0; //tangential sheet direction
	unsigned int tpos[] = {0,0,0};
	unsigned int optParaPos;
	for (size_t i=0;i<numCS;++i)
	{
		pos[0]=m_LM_pos[0][0][i];pos[1]=m_LM_pos[0][1][i];pos[2]=m_LM_pos[0][2][i];
		tpos[0]=pos[0];tpos[1]=pos[1];tpos[2]=pos[2];
		for (int n=0;n<3;++n)
		{
			tpos[0]=pos[0];tpos[1]=pos[1];tpos[2]=pos[2];
			t_dir = tanDir(n, pos[0], pos[1], pos[2]);
			G0 = Conductivity(n, pos[0], pos[1], pos[2])*Thickness(n, pos[0], pos[1], pos[2]);
			w0 = 8.0/ G0 / Thickness(n, pos[0], pos[1], pos[2])/MUE0;
			Omega_max = w_stop/w0;
			for (optParaPos=0;optParaPos<numOptPara;++optParaPos)
				if (omega_stop[optParaPos]>Omega_max)
					break;
			if (optParaPos>=numOptPara)
			{
				cerr << "Operator_Ext_ConductingSheet::BuildExtension(): Error, conductor thickness, conductivity or max. simulation frequency of interest is too high! Check parameter!" << endl;
				cerr << " --> max f: " << m_f_max << "Hz,  Conductivity: " << Conductivity(n, pos[0], pos[1], pos[2]) << "S/m, Thickness " << Thickness(n, pos[0], pos[1], pos[2])*1e6 << "um" << endl;
				optParaPos = numOptPara-1;
			}
			v_int_ADE[0][n][i]=0;
			v_ext_ADE[0][n][i]=0;
			v_int_ADE[1][n][i]=0;
			v_ext_ADE[1][n][i]=0;
			if (t_dir>=0)
			{
				wtl = m_Op->GetEdgeLength(n,pos)/m_Op->GetNodeWidth(t_dir,pos);
				factor = 1;
				if (tanDir(t_dir, tpos[0], tpos[1], tpos[2])<0)
					factor = 2;
				--tpos[t_dir];
				if (tanDir(t_dir, tpos[0], tpos[1], tpos[2])<0)
					factor = 2;

				L1 = l1[optParaPos]/G0/w0*factor;
				L2 = l2[optParaPos]/G0/w0*factor;
				R1 = r1[optParaPos]/G0*factor;
				R2 = r2[optParaPos]/G0*factor;
				G = G0*g[optParaPos]/factor;

				L1*=wtl;
				L2*=wtl;
				R1*=wtl;
				R2*=wtl;
				G/=wtl;

				Lmin = L1;
				if (L2<L1)
					Lmin = L2;
				const double ec[4] = {dT*dT/4.0*(16.0/Lmin + 1/L1 + 1/L2), G, 0, 0};
				m_Op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec);
				m_Op->Calc_ECOperatorPos(n,pos);

				v_int_ADE[0][n][i]=(2.0*L1-dT*R1)/(2.0*L1+dT*R1);
				v_ext_ADE[0][n][i]=dT/(L1+dT*R1/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
				v_int_ADE[1][n][i]=(2.0*L2-dT*R2)/(2.0*L2+dT*R2);
				v_ext_ADE[1][n][i]=dT/(L2+dT*R2/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
			}
		}
	}
	return true;
}
