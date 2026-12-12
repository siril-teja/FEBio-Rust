/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2020 University of Utah, The Trustees of Columbia University in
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
// Gamma-function helpers, written for FEBio-Rust from the definitions in the NIST Digital
// Library of Mathematical Functions (DLMF, https://dlmf.nist.gov), chapters 5 and 8.
#include "stdafx.h"
#include "gamma.h"
#include <cmath>

//---------------------------------------------------------------------------------
// natural logarithm of Gamma(x), x > 0
double gammaln(double x)
{
	return std::lgamma(x);
}

//---------------------------------------------------------------------------------
// 1/Gamma(x) for any real x; zero at the poles x = 0, -1, -2, ...
double gammainv(double x)
{
	if (x <= 0.0 && x == std::floor(x)) return 0.0;
	return 1.0 / std::tgamma(x);
}

//---------------------------------------------------------------------------------
// Regularized lower incomplete gamma function P(a,x) from its power series (DLMF 8.7.1)
//   P(a,x) = x^a e^-x / Gamma(a+1) * sum_k x^k / ((a+1)(a+2)...(a+k)),
// used for x < a + 1, where it converges fast.
static double gamma_P_series(double a, double x)
{
	double term = 1.0, sum = 1.0;
	for (int k = 1; k < 10000; ++k)
	{
		term *= x / (a + k);
		sum += term;
		if (std::fabs(term) <= 1e-17 * std::fabs(sum)) break;
	}
	return sum * std::exp(a * std::log(x) - x - std::lgamma(a + 1.0));
}

//---------------------------------------------------------------------------------
// Regularized upper incomplete gamma function Q(a,x) from the continued fraction
// (DLMF 8.9.2, in its even form)
//   Gamma(a,x) = e^-x x^a / (b0 + a1/(b1 + a2/(b2 + ...))),  b_n = x + 2n + 1 - a,
//   a_n = -n (n - a),
// evaluated with the modified Lentz algorithm; used for x >= a + 1.
static double gamma_Q_fraction(double a, double x)
{
	const double tiny = 1e-300;
	double f = x + 1.0 - a;
	if (f == 0.0) f = tiny;
	double C = f, D = 0.0;
	for (int n = 1; n < 10000; ++n)
	{
		const double an = -n * (n - a);
		const double bn = x + 2.0 * n + 1.0 - a;
		D = bn + an * D;
		if (D == 0.0) D = tiny;
		C = bn + an / C;
		if (C == 0.0) C = tiny;
		D = 1.0 / D;
		const double delta = C * D;
		f *= delta;
		if (std::fabs(delta - 1.0) <= 1e-16) break;
	}
	return std::exp(a * std::log(x) - x - std::lgamma(a)) / f;
}

//---------------------------------------------------------------------------------
// lower incomplete Gamma function gamma(a,x) = P(a,x) Gamma(a); a > 0, x >= 0
double gamma_inc_P(double a, double x)
{
	if (!(a > 0.0) || !(x >= 0.0)) return 0.0;
	if (x == 0.0) return 0.0;
	const double P = (x < a + 1.0 ? gamma_P_series(a, x) : 1.0 - gamma_Q_fraction(a, x));
	return P * std::tgamma(a);
}

//---------------------------------------------------------------------------------
// upper incomplete Gamma function Gamma(a,x) = Q(a,x) Gamma(a); a > 0, x >= 0
double gamma_inc_Q(double a, double x)
{
	if (!(a > 0.0) || !(x >= 0.0)) return 0.0;
	if (x == 0.0) return std::tgamma(a);
	const double Q = (x < a + 1.0 ? 1.0 - gamma_P_series(a, x) : gamma_Q_fraction(a, x));
	return Q * std::tgamma(a);
}
