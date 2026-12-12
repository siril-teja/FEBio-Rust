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
#include "FEBioMix.h"
#include "FEBiphasic.h"
#include "FEPermConstIso.h"
#include "FEPermHolmesMow.h"
#include "FEPermExpIso.h"
#include "FEPermRefIso.h"
#include "FEPermRefOrtho.h"
#include "FEPermRefTransIso.h"
#include "FESolventSupplyStarling.h"
#include "FEActiveConstantSupply.h"
#include "FEPorousNeoHookean.h"

#include "FEMixtureNormalTraction.h"
#include "FEFluidFlux.h"
#include "FEPressureStabilization.h"

#include "FESlidingInterface2.h"
#include "FESlidingInterfaceBiphasic.h"
#include "FESlidingInterfaceBiphasicMixed.h"
#include "FETiedBiphasicInterface.h"

#include "FEBiphasicSolver.h"

#include "FEBioMixPlot.h"
#include "FEBioMixData.h"

#include "FEMixDomainFactory.h"
#include "FEBiphasicSolidDomain.h"
#include "FEBiphasicShellDomain.h"


#include "FEFixedFluidPressure.h"
#include "FEPrescribedNodalFluidPressure.h"

#include "FEInitialEffectiveFluidPressure.h"
#include "FENodalFluidFlux.h"

#include "FEBiphasicModule.h"
#include "FEBiphasicAnalysis.h"
#include <FECore/FETimeStepController.h>

//-----------------------------------------------------------------------------
const char* FEBioMix::GetVariableName(FEBioMix::FEBIOMIX_VARIABLE var)
{
	switch (var)
	{
	case FLUID_PRESSURE: return "fluid pressure"; break;
	}

	assert(false);
	return nullptr;
}

//-----------------------------------------------------------------------------
//! Initialization of the FEBioMix module. This function registers all the classes
//! in this module with the FEBio framework.
void FEBioMix::InitModule()
{
//-----------------------------------------------------------------------------
// Domain factory
	FECoreKernel& febio = FECoreKernel::GetInstance();
	febio.RegisterDomain(new FEMixDomainFactory);

	// extensions to "solid" module
	febio.SetActiveModule("solid");
	REGISTER_FECORE_CLASS(FEPorousNeoHookean , "porous neo-Hookean");
	REGISTER_FECORE_CLASS(FEMixtureNormalTraction, "normal_traction");

//======================================================================
// setup the "biphasic" module
	febio.CreateModule(new FEBiphasicModule, "biphasic", 
		"{"
		"   \"title\" : \"Biphasic Analysis\","
		"   \"info\"  : \"Transient or quasi-static biphasic analysis.\""
		"}");

	febio.AddModuleDependency("solid");

	//-----------------------------------------------------------------------------
	// analyis classes (default type must match module name!)
	REGISTER_FECORE_CLASS(FEBiphasicAnalysis, "biphasic");

	//-----------------------------------------------------------------------------
	// solver classes
	REGISTER_FECORE_CLASS(FEBiphasicSolver      , "biphasic");

	//-----------------------------------------------------------------------------
	// Domain classes
	REGISTER_FECORE_CLASS(FEBiphasicSolidDomain, "biphasic-solid");
	REGISTER_FECORE_CLASS(FEBiphasicShellDomain, "biphasic-shell");

	//-----------------------------------------------------------------------------
	// Materials
	REGISTER_FECORE_CLASS(FEBiphasic             , "biphasic");
	REGISTER_FECORE_CLASS(FEPermConstIso         , "perm-const-iso");
	REGISTER_FECORE_CLASS(FEPermHolmesMow        , "perm-Holmes-Mow");
	REGISTER_FECORE_CLASS(FEPermExpIso           , "perm-exp-iso");
	REGISTER_FECORE_CLASS(FEPermRefIso           , "perm-ref-iso");
	REGISTER_FECORE_CLASS(FEPermRefOrtho         , "perm-ref-ortho");
	REGISTER_FECORE_CLASS(FEPermRefTransIso      , "perm-ref-trans-iso");
	REGISTER_FECORE_CLASS(FESolventSupplyStarling, "Starling");
	REGISTER_FECORE_CLASS(FEActiveConstantSupply , "active-const-supply");

	//-----------------------------------------------------------------------------
	// Boundary conditions
	REGISTER_FECORE_CLASS(FEFixedFluidPressure          , "zero fluid pressure");
	REGISTER_FECORE_CLASS(FEPrescribedNodalFluidPressure, "prescribed fluid pressure");
	REGISTER_FECORE_CLASS(FEPrescribedShellFluidPressure, "prescribed shell fluid pressure");

	//-----------------------------------------------------------------------------
	// Initial conditions
	REGISTER_FECORE_CLASS(FEInitialEffectiveFluidPressure, "initial fluid pressure");
	REGISTER_FECORE_CLASS(FEInitialShellEffectiveFluidPressure, "initial shell fluid pressure");

	//-----------------------------------------------------------------------------
	// Nodal loads
	REGISTER_FECORE_CLASS(FENodalFluidFlux, "nodal fluidflux");

	//-----------------------------------------------------------------------------
	// Surface loads
	REGISTER_FECORE_CLASS(FEFluidFlux         , "fluidflux");
	REGISTER_FECORE_CLASS(FEPressureStabilization, "pressure_stabilization");

	//-----------------------------------------------------------------------------
	// Contact interfaces
	REGISTER_FECORE_CLASS(FESlidingInterface2            , "sliding2");
	REGISTER_FECORE_CLASS(FESlidingInterfaceBiphasic     , "sliding-biphasic");
	REGISTER_FECORE_CLASS(FESlidingInterfaceBiphasicMixed, "sliding-biphasic-mixed");
	REGISTER_FECORE_CLASS(FETiedBiphasicInterface        , "tied-biphasic");

	//-----------------------------------------------------------------------------
	// classes derived from FEPlotData
	REGISTER_FECORE_CLASS(FEPlotEffectiveElasticity		         , "effective elasticity"            );
	REGISTER_FECORE_CLASS(FEPlotEffectiveFluidPressure		     , "effective fluid pressure"        );
	REGISTER_FECORE_CLASS(FEPlotEffectiveShellFluidPressure      , "effective shell fluid pressure"  );
	REGISTER_FECORE_CLASS(FEPlotActualFluidPressure              , "fluid pressure"                  );
	REGISTER_FECORE_CLASS(FEPlotFluidFlux                        , "fluid flux"                      );
	REGISTER_FECORE_CLASS(FEPlotNodalFluidFlux                   , "nodal fluid flux");
    REGISTER_FECORE_CLASS(FEPlotContactGapMP                     , "contact gap"         );
	REGISTER_FECORE_CLASS(FEPlotPressureGap					     , "pressure gap"        );
	REGISTER_FECORE_CLASS(FEPlotFluidForce                       , "fluid force"         );
	REGISTER_FECORE_CLASS(FEPlotFluidForce2                      , "fluid force2"        );
	REGISTER_FECORE_CLASS(FEPlotFluidLoadSupport                 , "fluid load support"  );
	REGISTER_FECORE_CLASS(FEPlotMixtureFluidFlowRate             , "fluid flow rate"     );
	REGISTER_FECORE_CLASS(FEPlotReferentialSolidVolumeFraction   , "referential solid volume fraction");
	REGISTER_FECORE_CLASS(FEPlotPorosity                         , "porosity"            );
	REGISTER_FECORE_CLASS(FEPlotPerm                             , "permeability"        );
	REGISTER_FECORE_CLASS(FEPlotSolidStress                      , "solid stress"        );
	REGISTER_FECORE_CLASS(FEPlotLocalFluidLoadSupport            , "local fluid load support"        );
	REGISTER_FECORE_CLASS(FEPlotEffectiveFrictionCoeff           , "effective friction coefficient"  );
	REGISTER_FECORE_CLASS(FEPlotPressureStabilization            , "pressure stabilization");

	//-----------------------------------------------------------------------------
	// Element log data
	REGISTER_FECORE_CLASS(FELogElemFluidPressure         , "p");
	REGISTER_FECORE_CLASS(FELogElemFluidFluxX            , "wx");
	REGISTER_FECORE_CLASS(FELogElemFluidFluxY            , "wy");
	REGISTER_FECORE_CLASS(FELogElemFluidFluxZ            , "wz");
	REGISTER_FECORE_CLASS(FELogElemPorosity              , "porosity");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 0     , "Kpxx");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 1     , "Kpyy");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 2     , "Kpzz");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 3     , "Kpxy");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 4     , "Kpyz");
	REGISTER_FECORE_CLASS_T(FELogElemPermeability_T, 5     , "Kpxz");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 0, "esxx");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 1, "esyy");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 2, "eszz");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 3, "esxy");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 4, "esyz");
	REGISTER_FECORE_CLASS_T(FELogElemSolidStress_T, 5, "esxz");

	febio.SetActiveModule(0);
}
