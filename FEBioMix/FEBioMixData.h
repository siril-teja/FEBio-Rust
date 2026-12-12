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



#pragma once
#include "FECore/NodeDataRecord.h"
#include "FECore/ElementDataRecord.h"
#include <FECore/DomainDataRecord.h>

//=============================================================================
// N O D E  D A T A
//=============================================================================

//-----------------------------------------------------------------------------
// return the (nodal) effective fluid pressure
class FELogNodeFluidPressure : public FELogNodeData
{
public:
    FELogNodeFluidPressure(FEModel* pfem) : FELogNodeData(pfem) {}
    double value(const FENode& node);
};

//-----------------------------------------------------------------------------
class FELogElemFluidPressure : public FELogElemData
{
public:
	FELogElemFluidPressure(FEModel* pfem) : FELogElemData(pfem){}
	double value(FEElement& el);
};

//-----------------------------------------------------------------------------
class FELogElemFluidFluxX : public FELogElemData
{
public:
	FELogElemFluidFluxX(FEModel* pfem) : FELogElemData(pfem){}
	double value(FEElement& el);
};

//-----------------------------------------------------------------------------
class FELogElemFluidFluxY : public FELogElemData
{
public:
	FELogElemFluidFluxY(FEModel* pfem) : FELogElemData(pfem){}
	double value(FEElement& el);
};

//-----------------------------------------------------------------------------
class FELogElemFluidFluxZ : public FELogElemData
{
public:
	FELogElemFluidFluxZ(FEModel* pfem) : FELogElemData(pfem){}
	double value(FEElement& el);
};

//-----------------------------------------------------------------------------
class FELogElemPorosity : public FELogElemData
{
public:
	FELogElemPorosity(FEModel* fem) : FELogElemData(fem) {}
	double value(FEElement& el);
};

//-----------------------------------------------------------------------------
class FELogElemPermeability : public FELogElemData
{
public:
	FELogElemPermeability(FEModel* fem, int n) : FELogElemData(fem) { m_comp = n; }
	double value(FEElement& el);
protected:
	int	m_comp;
};

template <int n>
class FELogElemPermeability_T : public FELogElemPermeability
{
public: FELogElemPermeability_T(FEModel* fem) : FELogElemPermeability(fem, n) {}
};

//-----------------------------------------------------------------------------
class FELogElemSolidStress : public FELogElemData
{
public:
	FELogElemSolidStress(FEModel* fem, int n) : FELogElemData(fem) { m_comp = n; }
	double value(FEElement& el);
protected:
	int	m_comp;
};

template <int n>
class FELogElemSolidStress_T : public FELogElemSolidStress
{
public: FELogElemSolidStress_T(FEModel* fem) : FELogElemSolidStress(fem, n) {}
};

