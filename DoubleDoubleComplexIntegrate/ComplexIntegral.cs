using DoubleDouble;
using DoubleDoubleComplex;
using DoubleDoubleIntegrate;
using System.Collections.ObjectModel;

namespace DoubleDoubleComplexIntegrate {
    public static class ComplexIntegral {
        private const int stencil_radius = 16;
        private static readonly ddouble[] derivative_weights = CreateDerivativeWeights();

        /// <summary>Integrates over a smooth path using a numerical derivative of <paramref name="c"/>.</summary>
        /// <remarks>The error is the difference between the quadrature rules. It excludes any error shared by their numerical derivatives.</remarks>
        public static (Complex value, ddouble error) Integrate(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b,
            GaussKronrodOrder order = GaussKronrodOrder.G31K63) {

            return IntegrateCore(f, c, null, a, b, order);
        }

        /// <summary>Integrates over a path using <paramref name="dc"/> as the derivative of <paramref name="c"/>.</summary>
        public static (Complex value, ddouble error) Integrate(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, Func<ddouble, Complex> dc, ddouble a, ddouble b,
            GaussKronrodOrder order = GaussKronrodOrder.G31K63) {

            ArgumentNullException.ThrowIfNull(dc);
            return IntegrateCore(f, c, dc, a, b, order);
        }

        /// <summary>Adaptively integrates over a smooth path using a numerical derivative of <paramref name="c"/>.</summary>
        /// <inheritdoc cref="AdaptiveIntegrate(Func{Complex, Complex}, Func{ddouble, Complex}, Func{ddouble, Complex}, ddouble, ddouble, ddouble, GaussKronrodOrder, int, long)" path="/remarks"/>
        public static (Complex value, ddouble error, long eval_points) AdaptiveIntegrate(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps,
            GaussKronrodOrder order = GaussKronrodOrder.G31K63, int maxdepth = -1, long discontinue_eval_points = -1) {

            return AdaptiveIntegrateCore(f, c, null, a, b, eps, order, maxdepth, discontinue_eval_points);
        }

        /// <summary>Adaptively integrates over a path using <paramref name="dc"/> as the derivative of <paramref name="c"/>.</summary>
        /// <remarks>
        /// A zero tolerance selects an automatic tolerance based on the magnitude of the integrand.
        /// A maximum depth of zero uses a single quadrature panel. A limit of -1 is unrestricted.
        /// The evaluation budget and returned count cover calls to <paramref name="f"/>.
        /// A nonempty interval requires at least one panel.
        /// The returned error estimate can exceed the requested tolerance when subdivision reaches a limit
        /// or the estimated rounding floor.
        /// </remarks>
        public static (Complex value, ddouble error, long eval_points) AdaptiveIntegrate(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, Func<ddouble, Complex> dc, ddouble a, ddouble b, ddouble eps,
            GaussKronrodOrder order = GaussKronrodOrder.G31K63, int maxdepth = -1, long discontinue_eval_points = -1) {

            ArgumentNullException.ThrowIfNull(dc);
            return AdaptiveIntegrateCore(f, c, dc, a, b, eps, order, maxdepth, discontinue_eval_points);
        }

        private static (Complex value, ddouble error) IntegrateCore(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, Func<ddouble, Complex>? dc,
            ddouble a, ddouble b, GaussKronrodOrder order) {

            ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)> points = ValidateAndGetPoints(f, c, a, b, order);
            if (a == b) {
                return (Complex.Zero, ddouble.Zero);
            }

            (Complex value, ddouble error, _) = IntegratePanel(f, c, dc, a, b, points);
            return (value, error);
        }

        private static (Complex value, ddouble error, long eval_points) AdaptiveIntegrateCore(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, Func<ddouble, Complex>? dc,
            ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order, int maxdepth, long discontinue_eval_points) {

            if (maxdepth < -1) {
                throw new ArgumentOutOfRangeException(nameof(maxdepth));
            }
            if (discontinue_eval_points < -1) {
                throw new ArgumentOutOfRangeException(nameof(discontinue_eval_points));
            }
            if (!(eps >= 0d)) {
                throw new ArgumentOutOfRangeException(nameof(eps), "The tolerance must be nonnegative.");
            }

            ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)> points = ValidateAndGetPoints(f, c, a, b, order);
            if (a == b) {
                return (Complex.Zero, ddouble.Zero, 0);
            }

            long eval_points = points.Count;
            (Complex value, ddouble error, ddouble scale) = IntegratePanel(f, c, dc, a, b, points);
            if (eps == 0d) {
                eps = ddouble.Ldexp(scale, -94);
            }

            PriorityQueue<(ddouble a, ddouble b, ddouble eps, int depth, Complex value, ddouble error, ddouble scale), ddouble> queue = new();
            queue.Enqueue((a, b, eps, 0, value, error, scale), -error);

            Complex value_sum = Complex.Zero;
            ddouble error_sum = ddouble.Zero;
            while (queue.TryDequeue(
                out (ddouble a, ddouble b, ddouble eps, int depth, Complex value, ddouble error, ddouble scale) panel, out _)) {

                ddouble mid = panel.a + ddouble.Ldexp(panel.b - panel.a, -1);
                bool can_split = (maxdepth < 0 || panel.depth < maxdepth)
                    && (discontinue_eval_points < 0 || discontinue_eval_points - eval_points >= 2L * points.Count)
                    && mid != panel.a && mid != panel.b;

                // The embedded estimate can reach the arithmetic noise floor before the requested tolerance.
                ddouble tolerance = ddouble.Max(panel.eps, ddouble.Ldexp(panel.scale, dc is null ? -94 : -99));
                if (!can_split || !(panel.error > tolerance) || !ddouble.IsFinite(panel.error)) {
                    value_sum += panel.value;
                    error_sum += panel.error;
                    continue;
                }

                ddouble half_eps = ddouble.Ldexp(panel.eps, -1);
                int depth = panel.depth + 1;
                (Complex value, ddouble error, ddouble scale) left = IntegratePanel(f, c, dc, panel.a, mid, points);
                (Complex value, ddouble error, ddouble scale) right = IntegratePanel(f, c, dc, mid, panel.b, points);
                queue.Enqueue((panel.a, mid, half_eps, depth, left.value, left.error, left.scale), -left.error);
                queue.Enqueue((mid, panel.b, half_eps, depth, right.value, right.error, right.scale), -right.error);
                eval_points += 2L * points.Count;
            }

            return (value_sum, error_sum, eval_points);
        }

        private static (Complex value, ddouble error, ddouble scale) IntegratePanel(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, Func<ddouble, Complex>? dc,
            ddouble a, ddouble b, ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)> points) {

            ddouble width = b - a;
            Complex gauss = Complex.Zero, kronrod = Complex.Zero;
            ddouble scale = ddouble.Zero;

            for (int i = 0; i < points.Count; i++) {
                (ddouble x, ddouble wg, ddouble wk) = points[i];
                ddouble t = MapNode(a, b, width, x);
                Complex dz = dc is null ? DifferentiatePath(c, a, b, width, x) : dc(t);
                Complex y = f(c(t)) * dz;
                Complex weighted = wk * y;

                kronrod += weighted;
                if ((i & 1) == 1) {
                    gauss += wg * y;
                }
                scale += ddouble.Max(ddouble.Abs(weighted.R), ddouble.Abs(weighted.I));
            }

            // The numerical derivative is taken in the normalized panel coordinate.
            if (dc is not null) {
                gauss *= width;
                kronrod *= width;
                scale *= ddouble.Abs(width);
            }

            return (kronrod, (kronrod - gauss).Norm, ddouble.Min(scale, ddouble.MaxValue));
        }

        private static ddouble MapNode(ddouble a, ddouble b, ddouble width, ddouble x) {
            return x <= 0.5d ? a + x * width : b - (1d - x) * width;
        }

        private static Complex DifferentiatePath(Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble width, ddouble x) {
            // Center a 32nd-order finite difference at the node and keep its samples inside the panel.
            ddouble h = ddouble.Min(1d / 64d, ddouble.Min(x, 1d - x) / stencil_radius);
            Complex sum = Complex.Zero;
            for (int i = stencil_radius; i >= 1; i--) {
                ddouble dx = i * h;
                sum += derivative_weights[i - 1] * (c(MapNode(a, b, width, x + dx)) - c(MapNode(a, b, width, x - dx)));
            }
            return sum / h;
        }

        private static ddouble[] CreateDerivativeWeights() {
            ddouble[] weights = new ddouble[stencil_radius];
            weights[0] = (ddouble)stencil_radius / (stencil_radius + 1);
            for (int i = 1; i < stencil_radius; i++) {
                weights[i] = -weights[i - 1] * (i * (stencil_radius - i)) / ((i + 1) * (stencil_radius + i + 1));
            }
            return weights;
        }

        private static ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)> ValidateAndGetPoints(
            Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, GaussKronrodOrder order) {

            ArgumentNullException.ThrowIfNull(f);
            ArgumentNullException.ThrowIfNull(c);
            if (!ddouble.IsFinite(b - a)) {
                throw new ArgumentException("The integration interval must have finite endpoints and width.", $"{nameof(a)},{nameof(b)}");
            }
            if (!GaussKronrodPoints.Table.TryGetValue(order, out ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)>? points)) {
                throw new ArgumentOutOfRangeException(nameof(order));
            }
            return points;
        }
    }
}
