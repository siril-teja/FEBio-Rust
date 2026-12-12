/*This file is part of the FEBio source code and is licensed under the MIT license
listed below.

See Copyright-FEBio.txt for details.

Copyright (c) 2021 University of Utah, The Trustees of Columbia University in
the City of New York, and others.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.*/



#include "stdafx.h"
#include "FEBioMixPlot.h"
#include "FEBiphasicSolidDomain.h"
#include "FEBiphasicShellDomain.h"
#include <FEBioMech/FEElasticSolidDomain.h>
#include <FEBioMech/FESlidingInterface.h>
#include "FEBiphasic.h"
#include "FEBiphasicContactSurface.h"
#include "FETiedBiphasicInterface.h"
#include "FEBioMech/FEDonnanEquilibrium.h"
#include "FEBioMech/FEElasticMixture.h"
#include <FECore/FEModel.h>
#include <FECore/writeplot.h>
#include <FECore/FEEdgeList.h>

//=============================================================================
//                       S U R F A C E    D A T A
//=============================================================================

//-----------------------------------------------------------------------------
// Plot local fluid load support
bool FEPlotLocalFluidLoadSupport::Save(FESurface& surf, FEDataStream& a)
{
    FEBiphasicContactSurface* pcs = dynamic_cast<FEBiphasicContactSurface*>(&surf);
    if (pcs == 0) return false;
    
    writeElementValue<double>(surf, a, [=](int nface) {
        double gn;
        pcs->GetLocalFLS(nface, gn);
        return gn;
    });
    return true;
}

//-----------------------------------------------------------------------------
// Plot effective friction coefficient
bool FEPlotEffectiveFrictionCoeff::Save(FESurface& surf, FEDataStream& a)
{
    FEBiphasicContactSurface* pcs = dynamic_cast<FEBiphasicContactSurface*>(&surf);
    if (pcs == 0) return false;
    
    writeElementValue<double>(surf, a, [=](int nface) {
        double gn;
        pcs->GetMuEffective(nface, gn);
        return gn;
    });
    return true;
}

//-----------------------------------------------------------------------------
bool FEPlotMixtureFluidFlowRate::Save(FESurface &surf, FEDataStream &a)
{
    FESurface* pcs = &surf;
    if (pcs == 0) return false;
    
    int NF = pcs->Elements();
    double fn = 0;    // initialize
    
    // calculate net flow rate normal to this surface
    for (int j = 0; j<NF; ++j)
    {
        FESurfaceElement& el = pcs->Element(j);
        
        // get the element this surface element belongs to
        FEElement* pe = el.m_elem[0].pe;
        if (pe)
        {
            // evaluate the average fluid flux in this element
            int nint = pe->GaussPoints();
            vec3d w(0, 0, 0);
            for (int n = 0; n<nint; ++n)
            {
                FEMaterialPoint& mp = *pe->GetMaterialPoint(n);
                FEBiphasicMaterialPoint* ptf = mp.ExtractData<FEBiphasicMaterialPoint>();
                if (ptf) w += ptf->m_w;
            }
            w /= nint;

			vec3d area = pcs->SurfaceNormal(el, 0, 0) * pcs->FaceArea(el);

            
            // Evaluate contribution to net flow rate across surface.
            fn += w*area;
        }
    }
    
    // save results
    a << fn;
    
    return true;
}

//-----------------------------------------------------------------------------
// Plot contact gap
bool FEPlotContactGapMP::Save(FESurface& surf, FEDataStream& a)
{
    FEContactSurface* pcs = dynamic_cast<FEContactSurface*>(&surf);
    if (pcs == 0) return false;
    
    writeAverageElementValue<double>(surf, a, [](const FEMaterialPoint& mp) {
        const FEContactMaterialPoint* pt = dynamic_cast<const FEContactMaterialPoint*>(&mp);
        double d = (pt ? pt->m_gap : 0);
        if (d == 0) {
            const FETiedBiphasicContactPoint* pd = dynamic_cast<const FETiedBiphasicContactPoint*>(&mp);
            vec3d vd = (pd ? pd->m_dg : vec3d(0,0,0));
            d = (pd ? vd.unit() : 0);
        }
        return d;
    });
    
    return true;
}

//-----------------------------------------------------------------------------
// Plot pressure gap
bool FEPlotPressureGap::Save(FESurface& surf, FEDataStream& a)
{
	FEBiphasicContactSurface* pcs = dynamic_cast<FEBiphasicContactSurface*>(&surf);
	if (pcs == 0) return false;
    
    writeAverageElementValue<double>(surf, a, [](const FEMaterialPoint& mp) {
		const FEBiphasicContactPoint* pt = dynamic_cast<const FEBiphasicContactPoint*>(&mp);
		return (pt ? pt->m_pg : 0);
	});

	return true;
}

//-----------------------------------------------------------------------------
bool FEPlotFluidForce::Save(FESurface &surf, FEDataStream &a)
{
	FEBiphasicContactSurface* pcs = dynamic_cast<FEBiphasicContactSurface*>(&surf);
	if (pcs == 0) return false;
    
	vec3d fn = pcs->GetFluidForce();
	a << fn;
    
	return true;
}

//-----------------------------------------------------------------------------
class FEFluidForce2
{
public:
	FEFluidForce2(FESurface& surf, vector<double>& nodalPressures) : m_surf(surf), m_nodalPressures(nodalPressures) {}

	FEFluidForce2(const FEFluidForce2& fl) : m_surf(fl.m_surf), m_nodalPressures(fl.m_nodalPressures) {}

	vec3d operator ()(const FEMaterialPoint& mp)
	{
		FEElement* pe = mp.m_elem;
		double pn[FEElement::MAX_NODES];
		int neln = pe->Nodes();
		for (int j = 0; j<neln; ++j) pn[j] = m_nodalPressures[pe->m_node[j]];

		FESurfaceElement& face = static_cast<FESurfaceElement&>(*pe);

		// get the base vectors
		vec3d g[2];
		m_surf.CoBaseVectors(face, mp.m_index, g);

		// normal (magnitude = area)
		vec3d n = g[0] ^ g[1];

		// gauss weight
		double w = face.GaussWeights()[mp.m_index];

		// fluid pressure
		double p = face.eval(pn, mp.m_index);

		// contact force
		return n*(w*p);
	}

private:
	FESurface&	m_surf;
	vector<double>& m_nodalPressures;
};

bool FEPlotFluidForce2::Save(FESurface &surf, FEDataStream &a)
{
	// get number of facets
	int NF = surf.Elements();
	if (NF == 0) return false;

	// this assumes that the surface sits on top of a single domain
	// so that we can figure out the domain from a single element
	FESurfaceElement& ref = surf.Element(0);
	if (ref.m_elem[0].pe == nullptr) return false;

	// get the element
	FEMesh& mesh = *surf.GetMesh();
	FEElement* el = ref.m_elem[0].pe;
	if (el == 0) return false;

	// get the domain this element belongs to
	FEMeshPartition* dom = el->GetMeshPartition();
	if (dom == 0) return false;

	// see if this is a biphasic domain
	FEBiphasicSolidDomain* biphasicDomain = dynamic_cast<FEBiphasicSolidDomain*>(dom);
	if (biphasicDomain == 0) return false;

	// The biphasic solid domain contains actual nodal pressures.
	// we want to evaluate this over the surface. 
	vector<double> nodalPressures;
	biphasicDomain->GetNodalPressures(nodalPressures);

	// calculate element values
	writeIntegratedElementValue<vec3d>(surf, a, FEFluidForce2(surf, nodalPressures));

	return true;
}

//-----------------------------------------------------------------------------
bool FEPlotFluidLoadSupport::Save(FESurface &surf, FEDataStream &a)
{
    FEBiphasicContactSurface* pcs = dynamic_cast<FEBiphasicContactSurface*>(&surf);
    if (pcs == 0) return false;
    
    double fn = pcs->GetFluidLoadSupport();
    a << fn;
    
    return true;
}

//-----------------------------------------------------------------------------
bool FEPlotActualFluidPressure::Save(FEDomain &dom, FEDataStream& a)
{
	FESolidDomain& bd = static_cast<FESolidDomain&>(dom);
    FEShellDomain& bsd = static_cast<FEShellDomain&>(dom);
	if ((dynamic_cast<FEBiphasicSolidDomain* >(&bd)))
	{
		writeAverageElementValue<double>(dom, a, [](const FEMaterialPoint& mp) {
			const FEBiphasicMaterialPoint* pt = mp.ExtractData<FEBiphasicMaterialPoint>();
			return (pt ? pt->m_pa : 0.0);
		});
		return true;
	}
    else if (dynamic_cast<FEElasticSolidDomain* >(&bd))
    {
        for (int i=0; i<bd.Elements(); ++i)
        {
            FESolidElement& el = bd.Element(i);
            FEElasticMixture* pem  = dynamic_cast<FEElasticMixture*> (dom.GetMaterial());
            
            if (pem == nullptr) return false;
            
            // extract fixed-charge density
            double ew = 0;
            for (int j=0; j<el.GaussPoints(); ++j)
            {
                FEMaterialPoint& mp = *el.GetMaterialPoint(j);
                FEElasticMixtureMaterialPoint& pt = *mp.ExtractData<FEElasticMixtureMaterialPoint>();
                for (int k=0; k<pem->Materials(); ++k) {
                    FEDonnanEquilibriumMaterialPoint* pd = pt.GetPointData(k)->ExtractData<FEDonnanEquilibriumMaterialPoint>();
                    if (pd) ew += pd->m_p;
                }
            }
            
            ew /= el.GaussPoints();
            
            a << ew;
        }
        return true;
    }
 
	return false;
}

//-----------------------------------------------------------------------------
bool FEPlotSolidStress::Save(FEDomain &dom, FEDataStream& a)
{
    FESolidDomain* bd = dynamic_cast<FESolidDomain*>(&dom);
    FEShellDomain* bsd = dynamic_cast<FEShellDomain*>(&dom);
    if (bd && (
               (dynamic_cast<FEBiphasicSolidDomain* >(bd))))
    {
        writeAverageElementValue<mat3ds>(dom, a, [](const FEMaterialPoint& mp) {
            const FEBiphasicMaterialPoint* pt = (mp.ExtractData<FEBiphasicMaterialPoint>());
            return (pt ? pt->m_ss : mat3ds(0.0));
        });
        return true;
    }
    else if (bsd && (
                     (dynamic_cast<FEBiphasicShellDomain*>(bsd))
                     ))
    {
        writeAverageElementValue<mat3ds>(dom, a, [](const FEMaterialPoint& mp) {
            const FEBiphasicMaterialPoint* pt = (mp.ExtractData<FEBiphasicMaterialPoint>());
            return (pt ? pt->m_ss : mat3ds(0.0));
        });
        return true;
    }
    
    return false;
}

//-----------------------------------------------------------------------------
bool FEPlotFluidFlux::Save(FEDomain &dom, FEDataStream& a)
{
	FESolidDomain* bd = dynamic_cast<FESolidDomain*>(&dom);
    FEShellDomain* bsd = dynamic_cast<FEShellDomain*>(&dom);
	if (bd && (
        (dynamic_cast<FEBiphasicSolidDomain* >(bd))))
	{
		writeAverageElementValue<vec3d>(dom, a, [](const FEMaterialPoint& mp) {
			const FEBiphasicMaterialPoint* pt = (mp.ExtractData<FEBiphasicMaterialPoint>());
			return (pt ? pt->m_w : vec3d(0.0));
		});
		return true;
	}
    else if (bsd && (
                     (dynamic_cast<FEBiphasicShellDomain*>(bsd))
                     ))
    {
		writeAverageElementValue<vec3d>(dom, a, [](const FEMaterialPoint& mp) {
			const FEBiphasicMaterialPoint* pt = (mp.ExtractData<FEBiphasicMaterialPoint>());
			return (pt ? pt->m_w : vec3d(0.0));
		});
		return true;
    }

	return false;
}

//-----------------------------------------------------------------------------
bool FEPlotNodalFluidFlux::Save(FEDomain &dom, FEDataStream& a)
{
	FESolidDomain& bd = static_cast<FESolidDomain&>(dom);
	if ((dynamic_cast<FEBiphasicSolidDomain* >(&bd)))
	{
		writeNodalProjectedElementValues<vec3d>(dom, a, [](const FEMaterialPoint& mp) {
			const FEBiphasicMaterialPoint* pt = mp.ExtractData<FEBiphasicMaterialPoint>();
			return pt->m_w;
		});
		return true;
	}
	return false;
}

//-----------------------------------------------------------------------------
bool FEPlotReferentialSolidVolumeFraction::Save(FEDomain &dom, FEDataStream& a)
{
	FEBiphasicInterface* pbm = dynamic_cast<FEBiphasicInterface*>(dom.GetMaterial());
	if (pbm == nullptr) return false;

	writeAverageElementValue<double>(dom, a, [=](const FEMaterialPoint& mp) {
		double phif0 = pbm->GetReferentialSolidVolumeFraction(mp);
		return phif0;
	});
	return true;
}

//-----------------------------------------------------------------------------
bool FEPlotPorosity::Save(FEDomain &dom, FEDataStream& a)
{
    FEBiphasicSolidDomain* bmd = dynamic_cast<FEBiphasicSolidDomain*>(&dom);
    FEBiphasicShellDomain* bsd = dynamic_cast<FEBiphasicShellDomain*>(&dom);
    if (bmd || bsd)
    {
        writeAverageElementValue<double>(dom, a, [](const FEMaterialPoint& mp) {
            const FEElasticMaterialPoint* et = (mp.ExtractData<FEElasticMaterialPoint>());
            const FEBiphasicMaterialPoint* pt = (mp.ExtractData<FEBiphasicMaterialPoint>());
            return (pt ? (1 - pt->m_phi0t/et->m_J) : 0.0);
        });
        return true;
    }
    return false;
}

//-----------------------------------------------------------------------------
bool FEPlotPerm::Save(FEDomain &dom, FEDataStream& a)
{
    FEBiphasic* bp = dom.GetMaterial()->ExtractProperty<FEBiphasic>();
    if (bp == 0) return false;

    writeAverageElementValue<mat3ds>(dom, a, [=](const FEMaterialPoint& mp) {
            return bp->Permeability(const_cast<FEMaterialPoint&>(mp));
        });
        return true;
}

//-----------------------------------------------------------------------------
bool FEPlotEffectiveFluidPressure::Save(FEDomain &dom, FEDataStream& a)
{
	FEBiphasicDomain*       pd = dynamic_cast<FEBiphasicDomain*      >(&dom);

	// special handling of mixed biphasic formulation
	if (pd)
	{
		// get the pressure dof index
		int dof_p = GetFEModel()->GetDOFIndex("p");
		if (dof_p == -1) return false;

		DOFS& dofs = GetFEModel()->GetDOFS();
		int varU = dofs.GetVariableIndex("displacement");
		int varP = dofs.GetVariableIndex("fluid pressure");

		int kd = dofs.GetVariableInterpolationOrder(varU);
		int kp = dofs.GetVariableInterpolationOrder(varP);
		if ((kd != 1) && (kp == 1))
		{
			int N = dom.Nodes();
			vector<double> p(N, 0.0);
			for (int i = 0; i < dom.Nodes(); ++i)
			{
				FENode& node = dom.Node(i);
				p[i] = node.get(dof_p);
			}

			FEEdgeList EL;
			if (EL.Create(&dom) == false) return false;

			for (int i = 0; i < EL.Edges(); ++i)
			{
				const FEEdgeList::EDGE& edge = EL.Edge(i);
				assert(edge.ntype == 3);
				p[edge.node[2]] = 0.5*(p[edge.node[0]] + p[edge.node[1]]);
			}

			a << p;

			return true;
		}
	}

	if (pd)
	{
		// get the pressure dof index
		int dof_p = GetFEModel()->GetDOFIndex("p");
		if (dof_p == -1) return false;

		// write the nodal values
		writeNodalValues<double>(dom, a, [=, &dom](int i) {
			FENode& node = dom.Node(i);
			return node.get(dof_p);
		});

		return true;
	}
	return false;
}

//-----------------------------------------------------------------------------
bool FEPlotEffectiveShellFluidPressure::Save(FEDomain &dom, FEDataStream& a)
{
	FEBiphasicShellDomain* pbsd = dynamic_cast<FEBiphasicShellDomain*>(&dom);
	if (pbsd)
	{
		// get the pressure dof index
		int dof_q = GetFEModel()->GetDOFIndex("q");
		assert(dof_q != -1);

		// write the nodal values
		writeNodalValues<double>(dom, a, [=, &dom](int i) {
			FENode& node = dom.Node(i);
			return node.get(dof_q);
		});

		return true;
	}
	return false;
}

//-----------------------------------------------------------------------------
bool FEPlotEffectiveElasticity::Save(FEDomain &dom, FEDataStream& a)
{
	FEBiphasic*       pb  = dynamic_cast<FEBiphasic      *> (dom.GetMaterial());
	if (pb == 0) return false;

	for (int i=0; i<dom.Elements(); ++i)
	{
		FEElement& el = dom.ElementRef(i);

		int nint = el.GaussPoints();
		double f = 1.0 / (double) nint;

		tens4ds s(0.0);
		for (int j=0; j<nint; ++j)
		{
			FEMaterialPoint& pt = *el.GetMaterialPoint(j);
            s += (pb->Tangent(pt)).supersymm();
		}
		s *= f;

		// store average elasticity
		a << s;
	}
	return true;
}

bool FEPlotPressureStabilization::Save(FEDomain& dom, FEDataStream& a)
{
	FEBiphasic* pb = dynamic_cast<FEBiphasic*>(dom.GetMaterial());
	if (pb == nullptr) return false;

	double tau_scale = pb->m_tau;

	writeAverageElementValue<double>(dom, a, [=](const FEMaterialPoint& mp) {
		const FEBiphasicMaterialPoint* bp = mp.ExtractData<FEBiphasicMaterialPoint>();
		return (bp ? tau_scale * bp->m_tau : 0.0);
		});

	return true;
}
