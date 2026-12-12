/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2026 University of Utah, The Trustees of Columbia University in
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
// Small dense linear algebra kernels, written for FEBio-Rust from the textbook algorithms
// (Golub & Van Loan, Matrix Computations, 4th ed.: Alg. 3.4.1 Gaussian elimination with
// partial pivoting, Alg. 8.5.3 cyclic Jacobi, Sec. 8.6.3 one-sided Jacobi SVD).
// Header-only templates: the matrix is accessed through a functor A(i,j) returning double&,
// so they work with double**, FECore::matrix and FECore::DenseMatrix alike.
#include <cmath>
#include <utility>

namespace dense_la {

//! In-place LU factorization with partial (row) pivoting, P A = L U, of the n x n matrix A.
//! L (unit diagonal) is stored below the diagonal, U on and above it. piv[k] is the row
//! exchanged with row k at step k. A zero pivot is replaced by `tiny` so that a singular
//! matrix still yields a (huge) solution, as FEBio's dense solvers always did; the
//! return value is false in that case.
template <class Acc>
bool lu_factor(int n, Acc A, int* piv, double tiny = 1e-20)
{
	bool regular = true;
	for (int k = 0; k < n; ++k)
	{
		// pivot: the largest magnitude in column k on or below the diagonal
		int p = k;
		double amax = std::fabs(A(k, k));
		for (int i = k + 1; i < n; ++i)
		{
			const double v = std::fabs(A(i, k));
			if (v > amax) { amax = v; p = i; }
		}
		piv[k] = p;
		if (p != k)
			for (int j = 0; j < n; ++j) std::swap(A(k, j), A(p, j));
		if (A(k, k) == 0.0) { A(k, k) = tiny; regular = false; }

		// eliminate below the pivot (rank-1 update of the trailing block)
		const double r = 1.0 / A(k, k);
		for (int i = k + 1; i < n; ++i)
		{
			const double lik = (A(i, k) *= r);
			if (lik != 0.0)
				for (int j = k + 1; j < n; ++j) A(i, j) -= lik * A(k, j);
		}
	}
	return regular;
}

//! Solves A x = b with the factors from lu_factor; b is overwritten with x.
template <class Acc>
void lu_solve(int n, Acc A, const int* piv, double* b)
{
	for (int k = 0; k < n; ++k)
		if (piv[k] != k) std::swap(b[k], b[piv[k]]);
	for (int i = 1; i < n; ++i)		// L y = P b
	{
		double s = b[i];
		for (int j = 0; j < i; ++j) s -= A(i, j) * b[j];
		b[i] = s;
	}
	for (int i = n - 1; i >= 0; --i)	// U x = y
	{
		double s = b[i];
		for (int j = i + 1; j < n; ++j) s -= A(i, j) * b[j];
		b[i] = s / A(i, i);
	}
}

//! Cosine and sine of the Jacobi rotation that zeroes the (p,q) entry of the symmetric
//! 2 x 2 block [app apq; apq aqq] (the smaller rotation angle, |theta| <= pi/4).
inline void jacobi_rotation(double app, double apq, double aqq, double& c, double& s)
{
	const double tau = (aqq - app) / (2.0 * apq);
	const double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
	c = 1.0 / std::sqrt(1.0 + t * t);
	s = t * c;
}

//! Eigenvalues and eigenvectors of the symmetric n x n matrix A by cyclic Jacobi sweeps.
//! A is overwritten (it becomes diagonal); d[i] = A(i,i) on return; V(:,i) is the unit
//! eigenvector of d[i]. Eigenvalues are not sorted. Returns false if not converged.
template <class Acc, class AccV>
bool sym_eigen(int n, Acc A, double* d, AccV V, int max_sweeps = 50)
{
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j) V(i, j) = (i == j ? 1.0 : 0.0);

	bool converged = false;
	for (int sweep = 0; sweep < max_sweeps; ++sweep)
	{
		// off-diagonal and diagonal sizes; stop when the off-diagonal part is negligible
		double off = 0.0, diag = 0.0;
		for (int i = 0; i < n; ++i)
		{
			diag += A(i, i) * A(i, i);
			for (int j = i + 1; j < n; ++j) off += A(i, j) * A(i, j);
		}
		if (off <= 1e-34 * diag || off == 0.0) { converged = true; break; }

		for (int p = 0; p < n - 1; ++p)
			for (int q = p + 1; q < n; ++q)
			{
				const double apq = A(p, q);
				if (apq == 0.0) continue;
				double c, s;
				jacobi_rotation(A(p, p), apq, A(q, q), c, s);
				// A <- J^T A J with J = I except J(p,p)=J(q,q)=c, J(p,q)=s, J(q,p)=-s
				for (int k = 0; k < n; ++k)
				{
					const double akp = A(k, p), akq = A(k, q);
					A(k, p) = c * akp - s * akq;
					A(k, q) = s * akp + c * akq;
				}
				for (int k = 0; k < n; ++k)
				{
					const double apk = A(p, k), aqk = A(q, k);
					A(p, k) = c * apk - s * aqk;
					A(q, k) = s * apk + c * aqk;
				}
				A(p, q) = A(q, p) = 0.0;
				for (int k = 0; k < n; ++k)
				{
					const double vkp = V(k, p), vkq = V(k, q);
					V(k, p) = c * vkp - s * vkq;
					V(k, q) = s * vkp + c * vkq;
				}
			}
	}
	for (int i = 0; i < n; ++i) d[i] = A(i, i);
	return converged;
}

//! Thin singular value decomposition A = U diag(w) V^T of the m x n matrix A by one-sided
//! (Hestenes) Jacobi rotations of its columns. A is overwritten with U (m x n; a column
//! whose singular value is zero is set to zero), w has n entries (not sorted), V is n x n.
//! Returns false if not converged.
template <class Acc, class AccV>
bool svd(int m, int n, Acc A, double* w, AccV V, int max_sweeps = 60)
{
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j) V(i, j) = (i == j ? 1.0 : 0.0);

	const double eps = 1e-15;
	// columns whose squared norm is below this are numerically zero and are not rotated
	double frob2 = 0.0;
	for (int i = 0; i < m; ++i)
		for (int j = 0; j < n; ++j) frob2 += A(i, j) * A(i, j);
	const double tiny2 = eps * eps * frob2;
	bool converged = false;
	for (int sweep = 0; sweep < max_sweeps; ++sweep)
	{
		bool rotated = false;
		for (int p = 0; p < n - 1; ++p)
			for (int q = p + 1; q < n; ++q)
			{
				// 2 x 2 Gram matrix of columns p and q
				double alpha = 0.0, beta = 0.0, gamma = 0.0;
				for (int i = 0; i < m; ++i)
				{
					alpha += A(i, p) * A(i, p);
					beta += A(i, q) * A(i, q);
					gamma += A(i, p) * A(i, q);
				}
				if (alpha <= tiny2 || beta <= tiny2) continue;
				if (gamma == 0.0 || std::fabs(gamma) <= eps * std::sqrt(alpha * beta)) continue;
				rotated = true;
				double c, s;
				jacobi_rotation(alpha, gamma, beta, c, s);
				for (int i = 0; i < m; ++i)
				{
					const double aip = A(i, p), aiq = A(i, q);
					A(i, p) = c * aip - s * aiq;
					A(i, q) = s * aip + c * aiq;
				}
				for (int i = 0; i < n; ++i)
				{
					const double vip = V(i, p), viq = V(i, q);
					V(i, p) = c * vip - s * viq;
					V(i, q) = s * vip + c * viq;
				}
			}
		if (!rotated) { converged = true; break; }
	}

	// singular values are the column norms; normalize the columns to get U. Values below
	// max(m,n) * eps * w_max are round-off of an exact zero and are set to zero (the usual
	// numerical-rank tolerance), so that pseudo-inverses skip them.
	double wmax = 0.0;
	for (int j = 0; j < n; ++j)
	{
		double s = 0.0;
		for (int i = 0; i < m; ++i) s += A(i, j) * A(i, j);
		w[j] = std::sqrt(s);
		if (w[j] > wmax) wmax = w[j];
	}
	const double wtol = (m > n ? m : n) * 2.2e-16 * wmax;
	for (int j = 0; j < n; ++j)
	{
		if (w[j] <= wtol) w[j] = 0.0;
		const double r = (w[j] > 0.0 ? 1.0 / w[j] : 0.0);
		for (int i = 0; i < m; ++i) A(i, j) *= r;
	}
	return converged;
}

} // namespace dense_la
