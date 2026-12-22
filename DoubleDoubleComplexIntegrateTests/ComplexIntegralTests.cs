using DoubleDouble;
using DoubleDoubleComplex;
using DoubleDoubleComplexIntegrate;
using DoubleDoubleIntegrate;

namespace DoubleDoubleComplexIntegrateTest {
    [TestClass]
    public class ComplexIntegralTests {
        private const GaussKronrodOrder LowOrder = GaussKronrodOrder.G3K7;

        [TestMethod]
        public void AdaptiveIntegrateDiagonalPolynomial() {
            (Complex value, ddouble error, long eval_points) result =
                ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (t, t), 0, 1, eps: 1e-28);

            ddouble two_thirds = (ddouble)2 / 3;
            AssertClose((-two_thirds, two_thirds), result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void AdaptiveIntegratePiecewiseLinearPath() {
            (Complex value, ddouble error, long eval_points) horizontal =
                ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (t, 0), 0, 1, eps: 1e-28);
            (Complex value, ddouble error, long eval_points) vertical =
                ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (1, t), 0, 1, eps: 1e-28);

            ddouble third = (ddouble)1 / 3;
            AssertClose(third, horizontal.value, 1e-28);
            AssertClose((-2 * third, 2 * third), horizontal.value + vertical.value, 1e-28);
        }

        [TestMethod]
        public void AdaptiveIntegrateCircleWithNumericalDerivative() {
            ddouble period = 2 * ddouble.Pi;
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                z => 1 / z, UnitCircle, 0, period, eps: 1e-28, discontinue_eval_points: 1024);

            AssertClose((0, period), result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void IntegrateCircleWithAnalyticDerivative() {
            ddouble period = 2 * ddouble.Pi;
            (Complex value, ddouble error) result =
                ComplexIntegral.Integrate(z => 1 / z, UnitCircle, UnitCircleDerivative, 0, period);

            AssertClose((0, period), result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void IntegrateConjugateAlongParabola() {
            Complex Path(ddouble t) {
                Assert.IsTrue(t >= 0d && t <= 1d);
                return Parabola(t);
            }

            (Complex value, ddouble error) result =
                ComplexIntegral.Integrate(Complex.Conjugate, Path, 0, 1, GaussKronrodOrder.G4K9);
            Complex expected = (1, (ddouble)1 / 3);

            AssertClose(expected, result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void AdaptiveIntegrateReversedParabola() {
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                Complex.Conjugate, Parabola, ParabolaDerivative, 1, 0, eps: 1e-28);

            AssertClose((-1, -(ddouble)1 / 3), result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void AdaptiveIntegrateRefinesUntilTolerance() {
            const double tolerance = 1e-12;
            int evaluations = 0;
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                z => { evaluations++; return Complex.Exp(z); },
                t => t, _ => Complex.One, 0, 1, tolerance, LowOrder);

            Assert.IsGreaterThan(7L, result.eval_points);
            Assert.AreEqual((long)evaluations, result.eval_points);
            Assert.IsTrue(result.error <= tolerance);
            AssertClose(ddouble.Exp(1) - 1, result.value, tolerance);
        }

        [TestMethod]
        public void AdaptiveIntegrateHonorsMaximumDepth() {
            ddouble a = ddouble.Ldexp(1, 1023);
            ddouble b = a + ddouble.Ldexp(1, 1020);
            Complex Path(ddouble t) => ddouble.Ldexp(t - a, -1020);
            static Complex Tangent(ddouble _) => ddouble.Ldexp(1, -1020);

            (Complex value, ddouble error) fixed_result =
                ComplexIntegral.Integrate(Complex.Exp, Path, Tangent, a, b, LowOrder);
            (Complex value, ddouble error, long eval_points) depth_zero = ComplexIntegral.AdaptiveIntegrate(
                Complex.Exp, Path, Tangent, a, b, 1e-20, LowOrder, maxdepth: 0);
            (Complex value, ddouble error, long eval_points) depth_one = ComplexIntegral.AdaptiveIntegrate(
                Complex.Exp, Path, Tangent, a, b, 1e-20, LowOrder, maxdepth: 1);

            Assert.AreEqual(fixed_result.value, depth_zero.value);
            Assert.AreEqual(fixed_result.error, depth_zero.error);
            Assert.AreEqual(7L, depth_zero.eval_points);
            Assert.AreEqual(21L, depth_one.eval_points);
            Assert.IsTrue(depth_one.error < depth_zero.error);
        }

        [TestMethod]
        public void AdaptiveIntegrateHonorsEvaluationBudget() {
            foreach ((long budget, long expected_evaluations) in new (long, long)[] { (0, 7), (20, 7), (21, 21), (34, 21), (35, 35) }) {
                int evaluations = 0;
                (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                    z => { evaluations++; return Complex.Exp(z); },
                    t => t, _ => Complex.One, 0, 1, 1e-20, LowOrder, discontinue_eval_points: budget);

                Assert.AreEqual(expected_evaluations, result.eval_points, $"Budget {budget}");
                Assert.AreEqual(expected_evaluations, (long)evaluations, $"Budget {budget}");
                AssertClose(ddouble.Exp(1) - 1, result.value, 1e-14);
            }
        }

        [TestMethod]
        public void ZeroWidthIntervalSkipsCallbacks() {
            static Complex UnexpectedCall() => throw new InvalidOperationException("The interval has zero width.");

            (Complex value, ddouble error) fixed_result =
                ComplexIntegral.Integrate(_ => UnexpectedCall(), _ => UnexpectedCall(), 2, 2);
            (Complex value, ddouble error, long eval_points) adaptive_result = ComplexIntegral.AdaptiveIntegrate(
                _ => UnexpectedCall(), _ => UnexpectedCall(), _ => UnexpectedCall(), 2, 2, eps: 0);

            Assert.AreEqual((Complex.Zero, ddouble.Zero), fixed_result);
            Assert.AreEqual((Complex.Zero, ddouble.Zero, 0L), adaptive_result);
        }

        [TestMethod]
        public void AutomaticToleranceHandlesCancellation() {
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                z => z * z, UnitCircle, UnitCircleDerivative, 0, 2 * ddouble.Pi, eps: 0);

            AssertClose(Complex.Zero, result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
            Assert.AreEqual(63L, result.eval_points);
        }

        [TestMethod]
        public void InvalidArgumentsAreRejected() {
            static Complex Identity(Complex z) => z;
            static Complex Path(ddouble t) => t;

            Assert.ThrowsExactly<ArgumentNullException>(() => ComplexIntegral.Integrate(null!, Path, 0, 1));
            Assert.ThrowsExactly<ArgumentNullException>(() => ComplexIntegral.Integrate(Identity, null!, 0, 1));
            Assert.ThrowsExactly<ArgumentNullException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, null!, 0, 1, 1e-28));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexIntegral.Integrate(Identity, Path, ddouble.NaN, 1));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, 0, ddouble.PositiveInfinity, 1e-28));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, -ddouble.MaxValue, ddouble.MaxValue, 1e-28));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => ComplexIntegral.Integrate(Identity, Path, 0, 1, (GaussKronrodOrder)0));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, 0, 1, -1));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, 0, 1, ddouble.NaN));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, 0, 1, 1e-28, maxdepth: -2));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => ComplexIntegral.AdaptiveIntegrate(Identity, Path, 0, 1, 1e-28, discontinue_eval_points: -2));
        }

        [TestMethod]
        public void AdaptiveIntegrateClockwiseTwiceAroundShiftedPole() {
            Complex pole = (2, -1);
            ddouble angle = 4 * ddouble.Pi;

            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                z => 1 / (z - pole), t => pole + 3 * UnitCircle(t), angle, 0, eps: 1e-27);

            AssertClose((0, -angle), result.value, 1e-27);
            Assert.IsTrue(result.error <= 1e-27);
        }

        [TestMethod]
        public void AdaptiveIntegrateCircleWithExteriorPole() {
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                z => 1 / (z - 2), UnitCircle, UnitCircleDerivative, 0, 2 * ddouble.Pi, eps: 1e-27, maxdepth: 12);

            AssertClose(Complex.Zero, result.value, 1e-27);
            Assert.IsTrue(result.error <= 1e-27);
        }

        [TestMethod]
        public void IntegrateConjugateAlongSpiral() {
            (Complex value, ddouble error) result =
                ComplexIntegral.Integrate(Complex.Conjugate, t => (1 + t) * UnitCircle(3 * t), 0, 1);

            AssertClose((1.5, 7), result.value, 1e-27);
            Assert.IsTrue(result.error <= 1e-27);
        }

        [TestMethod]
        public void AdaptiveIntegrateConstantPathWithAutomaticTolerance() {
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                Complex.Exp, _ => (2, -1), -5, 1, eps: 0, order: LowOrder);

            Assert.AreEqual(Complex.Zero, result.value);
            Assert.AreEqual(ddouble.Zero, result.error);
            Assert.AreEqual(7L, result.eval_points);
        }

        [TestMethod]
        public void IntegrateVerticalSegmentSamplesOnlyInteriorWithAnalyticDerivative() {
            static Complex Path(ddouble t) {
                Assert.IsTrue(t > -2 && t < -1);
                return (2, 3 * t + 2);
            }

            static Complex Tangent(ddouble t) {
                Assert.IsTrue(t > -2 && t < -1);
                return (0, 3);
            }

            (Complex value, ddouble error) result = ComplexIntegral.Integrate(z => z, Path, Tangent, -2, -1);

            AssertClose((7.5, 6), result.value, 1e-28);
            Assert.IsTrue(result.error <= 1e-28);
        }

        [TestMethod]
        public void AdaptiveIntegrateResolvesOffCenterPeak() {
            const double tolerance = 1e-14;
            static Complex Peak(Complex z) {
                ddouble x = 32 * z.R - 12;
                return 1 / (1 + x * x);
            }

            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                Peak, t => t, _ => Complex.One, 0, 1, tolerance, LowOrder, maxdepth: 16, discontinue_eval_points: 8192);
            ddouble expected = (ddouble.Atan(12) + ddouble.Atan(20)) / 32;

            Assert.IsGreaterThan(7L, result.eval_points);
            AssertClose(expected, result.value, tolerance);
            Assert.IsTrue(result.error <= tolerance, $"Estimated error {result.error} after {result.eval_points} evaluations.");
        }

        [TestMethod]
        public void AdaptiveIntegrateAppliesBothSubdivisionLimits() {
            static Complex Path(ddouble t) => t;
            static Complex Tangent(ddouble _) => Complex.One;

            (Complex value, ddouble error, long eval_points) depth_limited = ComplexIntegral.AdaptiveIntegrate(
                Complex.Exp, Path, Tangent, 0, 1, 1e-20, LowOrder, maxdepth: 1, discontinue_eval_points: 35);
            (Complex value, ddouble error, long eval_points) budget_limited = ComplexIntegral.AdaptiveIntegrate(
                Complex.Exp, Path, Tangent, 0, 1, 1e-20, LowOrder, maxdepth: 2, discontinue_eval_points: 20);

            Assert.AreEqual(21L, depth_limited.eval_points);
            Assert.AreEqual(7L, budget_limited.eval_points);
            Assert.IsTrue(depth_limited.error < budget_limited.error);
        }

        [TestMethod]
        public void AdaptiveIntegrateSupportsEveryQuadratureOrder() {
            foreach (GaussKronrodOrder order in Enum.GetValues<GaussKronrodOrder>()) {
                int evaluations = 0;
                Complex Integrand(Complex z) {
                    evaluations++;
                    return z;
                }

                (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                    Integrand, Parabola, ParabolaDerivative, 0, 1, 1e-28, order, maxdepth: 0);

                Assert.AreEqual(2 * (int)order + 1, evaluations, order.ToString());
                Assert.AreEqual((long)evaluations, result.eval_points, order.ToString());
                AssertClose(Complex.ImaginaryOne, result.value, 1e-28);
                Assert.IsTrue(result.error <= 1e-28, $"Estimated error {result.error} for {order}.");
            }
        }

        [TestMethod]
        public void AdaptiveIntegratePropagatesNaNWithoutRefinement() {
            (Complex value, ddouble error, long eval_points) result = ComplexIntegral.AdaptiveIntegrate(
                _ => Complex.NaN, t => t, _ => Complex.One, 0, 1, 1e-28, LowOrder, discontinue_eval_points: 21);

            Assert.IsTrue(Complex.IsNaN(result.value));
            Assert.IsTrue(ddouble.IsNaN(result.error));
            Assert.AreEqual(7L, result.eval_points);
        }

        [TestMethod]
        public void AdaptiveIntegrateStopsWhenMidpointCannotBeRepresented() {
            ddouble a = 1 + ddouble.Ldexp(1, -54);
            ddouble b = ddouble.BitIncrement(a);
            Complex Sample(Complex z) => z.R == a ? 1 : 3;
            static Complex Path(ddouble t) => t;
            static Complex Tangent(ddouble _) => Complex.One;

            (Complex value, ddouble error) fixed_result =
                ComplexIntegral.Integrate(Sample, Path, Tangent, a, b, LowOrder);
            (Complex value, ddouble error, long eval_points) adaptive_result = ComplexIntegral.AdaptiveIntegrate(
                Sample, Path, Tangent, a, b, 1e-40, LowOrder, discontinue_eval_points: 21);

            Assert.IsTrue(fixed_result.error > 1e-40);
            Assert.AreEqual(fixed_result.value, adaptive_result.value);
            Assert.AreEqual(fixed_result.error, adaptive_result.error);
            Assert.AreEqual(7L, adaptive_result.eval_points);
        }

        private static Complex UnitCircle(ddouble t) => Complex.Exp((0, t));
        private static Complex UnitCircleDerivative(ddouble t) => Complex.ImaginaryOne * UnitCircle(t);
        private static Complex Parabola(ddouble t) => (t, t * t);
        private static Complex ParabolaDerivative(ddouble t) => (1, 2 * t);

        private static void AssertClose(Complex expected, Complex actual, ddouble tolerance) {
            ddouble error = (actual - expected).Norm;
            Assert.IsTrue(error <= tolerance, $"Expected {expected}, got {actual} (absolute error {error}).");
        }
    }
}
