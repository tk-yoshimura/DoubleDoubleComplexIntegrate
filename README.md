# DoubleDoubleComplexIntegrate

Double-double complex contour integration using Gauss–Kronrod quadrature over finite parameter intervals.

## Requirement

.NET 10.0\
[DoubleDouble](https://github.com/tk-yoshimura/DoubleDouble)\
[DoubleDoubleComplex](https://github.com/tk-yoshimura/DoubleDoubleComplex)\
[DoubleDoubleIntegrate](https://github.com/tk-yoshimura/DoubleDoubleIntegrate)

## Install

[Download DLL](https://github.com/tk-yoshimura/DoubleDoubleComplexIntegrate/releases)\
[Download Nuget](https://www.nuget.org/packages/tyoshimura.doubledouble.complexintegrate/)

## Usage

### Integrate `1/z` around the unit circle

The path $c(t)=e^{it}$ traverses the unit circle counterclockwise as $t$ goes from $0$ to $2\pi$. The integral of $f(z)=1/z$ along this path is $2\pi i$, approximately `6.283185307179586i`.

- Pass the path `c` to let the library differentiate it numerically.
- To supply the analytic derivative $c'(t)=i\,c(t)$, pass `dc` immediately after `c`.

```csharp
using System;
using DoubleDouble;
using DoubleDoubleComplex;
using DoubleDoubleComplexIntegrate;

Complex F(Complex z) => 1 / z;
Complex C(ddouble t) => Complex.Exp((0, t));
Complex Dc(ddouble t) => Complex.ImaginaryOne * C(t);

ddouble end = 2 * ddouble.Pi;

(Complex value, ddouble error, long eval_points) numerical =
    ComplexIntegral.AdaptiveIntegrate(F, C, 0, end, eps: 1e-28);
(Complex value, ddouble error, long eval_points) analytic =
    ComplexIntegral.AdaptiveIntegrate(F, C, Dc, 0, end, eps: 1e-28);

Console.WriteLine($"Numerical derivative: {numerical.value}");
Console.WriteLine($"Analytic derivative:  {analytic.value}");
```

`AdaptiveIntegrate` returns the integral `value`, the `error` estimate from the difference between the Gauss and Kronrod rules, and the number of integrand evaluations as `eval_points`. Set `eps` to the target absolute tolerance. For a single quadrature panel, call `Integrate` with the same argument order and omit `eps`.

## Licence

[MIT](LICENSE)
