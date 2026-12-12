/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2022 University of Utah, The Trustees of Columbia University in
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
// Modified Bessel functions I0, I1, K0, K1 of real argument from the polynomial
// approximations of Abramowitz & Stegun, Handbook of Mathematical Functions (1964),
// formulas 9.8.1-9.8.8 (|error| < 2e-7 relative to the leading factor).
#include "stdafx.h"
#include "besselIK.h"
#include <cmath>

// c[0] + c[1] y + ... + c[n-1] y^(n-1) (Horner)
static double poly(const double* c, int n, double y)
{
	double s = c[n - 1];
	for (int i = n - 2; i >= 0; --i) s = s * y + c[i];
	return s;
}

// A&S 9.8.1 (t = x/3.75, |x| <= 3.75; series in t^2) and 9.8.2 (x >= 3.75; series in 1/t)
static const double I0_small[] = { 1.0, 3.5156229, 3.0899424, 1.2067492, 0.2659732, 0.0360768, 0.0045813 };
static const double I0_large[] = { 0.39894228, 0.01328592, 0.00225319, -0.00157565, 0.00916281,
	-0.02057706, 0.02635537, -0.01647633, 0.00392377 };
// A&S 9.8.3 and 9.8.4
static const double I1_small[] = { 0.5, 0.87890594, 0.51498869, 0.15084934, 0.02658733, 0.00301532, 0.00032411 };
static const double I1_large[] = { 0.39894228, -0.03988024, -0.00362018, 0.00163801, -0.01031555,
	0.02282967, -0.02895312, 0.01787654, -0.00420059 };
// A&S 9.8.5 (x <= 2; series in (x/2)^2) and 9.8.6 (x >= 2; series in 2/x)
static const double K0_small[] = { -0.57721566, 0.42278420, 0.23069756, 0.03488590, 0.00262698, 0.00010750, 0.00000740 };
static const double K0_large[] = { 1.25331414, -0.07832358, 0.02189568, -0.01062446, 0.00587872, -0.00251540, 0.00053208 };
// A&S 9.8.7 and 9.8.8
static const double K1_small[] = { 1.0, 0.15443144, -0.67278579, -0.18156897, -0.01919402, -0.00110404, -0.00004686 };
static const double K1_large[] = { 1.25331414, 0.23498619, -0.03655620, 0.01504268, -0.00780353, 0.00325614, -0.00068245 };

template <int N> static double poly(const double (&c)[N], double y) { return poly(c, N, y); }

// modified Bessel function of the first kind I0(x) (real x)
double i0(double x)
{
	const double ax = std::fabs(x);
	if (ax < 3.75)
	{
		const double t = x / 3.75;
		return poly(I0_small, t * t);
	}
	return std::exp(ax) / std::sqrt(ax) * poly(I0_large, 3.75 / ax);
}

// modified Bessel function of the first kind I1(x) (real x)
double i1(double x)
{
	const double ax = std::fabs(x);
	double r;
	if (ax < 3.75)
	{
		const double t = x / 3.75;
		r = ax * poly(I1_small, t * t);
	}
	else
		r = std::exp(ax) / std::sqrt(ax) * poly(I1_large, 3.75 / ax);
	return (x < 0.0 ? -r : r);
}

// modified Bessel function of the second kind K0(x) (x > 0)
double k0(double x)
{
	if (x <= 2.0)
	{
		const double h = 0.5 * x;
		return -std::log(h) * i0(x) + poly(K0_small, h * h);
	}
	return std::exp(-x) / std::sqrt(x) * poly(K0_large, 2.0 / x);
}

// modified Bessel function of the second kind K1(x) (x > 0)
double k1(double x)
{
	if (x <= 2.0)
	{
		const double h = 0.5 * x;
		return std::log(h) * i1(x) + poly(K1_small, h * h) / x;
	}
	return std::exp(-x) / std::sqrt(x) * poly(K1_large, 2.0 / x);
}
