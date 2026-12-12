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
#include "LUSolver.h"
#include "dense_la.h"
#include <math.h>

//-----------------------------------------------------------------------------
LUSolver::LUSolver(FEModel* fem) : LinearSolver(fem), m_pA(nullptr)
{

}

//-----------------------------------------------------------------------------
//! Create a sparse matrix
SparseMatrix* LUSolver::CreateSparseMatrix(Matrix_Type ntype)
{ 
	return (m_pA = new FECore::DenseMatrix()); 
}

//-----------------------------------------------------------------------------
void LUSolver::SetMatrix(FECore::DenseMatrix* pA) 
{ 
	m_pA = pA; 
}

//-----------------------------------------------------------------------------
bool LUSolver::PreProcess()
{
	// We don't need to do any preprocessing for this solver
	return LinearSolver::PreProcess();
}

//-----------------------------------------------------------------------------
bool LUSolver::Factor()
{
	FECore::DenseMatrix& a = *m_pA;
	const int n = a.Rows();

	// a zero row makes the matrix singular
	for (int i = 0; i < n; ++i)
	{
		bool zero = true;
		for (int j = 0; j < n && zero; ++j) zero = (a(i, j) == 0.0);
		if (zero) return false;
	}

	// LU factorization with partial pivoting (see dense_la.h)
	indx.resize(n);
	dense_la::lu_factor(n, [&a](int i, int j) -> double& { return a(i, j); }, indx.data());
	return true;
}

//-----------------------------------------------------------------------------
bool LUSolver::BackSolve(double* x, double* b)
{
	FECore::DenseMatrix& a = *m_pA;
	const int n = a.Rows();
	for (int i = 0; i < n; i++) x[i] = b[i];
	dense_la::lu_solve(n, [&a](int i, int j) -> double& { return a(i, j); }, indx.data(), x);
	return true;
}

//-----------------------------------------------------------------------------
void LUSolver::Destroy()
{
	// nothing to destroy
	LinearSolver::Destroy();
}
