using DoubleDouble;
using DoubleDoubleComplex;
using DoubleDoubleIntegrate;
using System.Collections.ObjectModel;
using System.Diagnostics;

namespace DoubleDoubleComplexIntegrate {
    public static class ComplexIntegral {

        public static (Complex value, ddouble error) Integrate(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, GaussKronrodOrder order = GaussKronrodOrder.G31K63) {
            ReadOnlyCollection<(ddouble x, ddouble wg, ddouble wk)> ps = GaussKronrodPoints.Table[order];

            Complex sg = ddouble.Zero, sk = ddouble.Zero;
            ddouble r = b - a;

            if (!Complex.IsFinite(r)) {
                throw new ArgumentException("Invalid integation interval.", $"{nameof(a)},{nameof(b)}");
            }

            for (int i = 0; i < ps.Count; i++) {
                ddouble x = ps[i].x;
                ddouble u = x * r + a;

                Complex y = f(c(u));

                sk += ps[i].wk * y;

                if ((i & 1) == 1) {
                    sg += ps[i].wg * y;
                }
            }

            Complex cr = c(b) - c(a);

            sk *= cr;
            sg *= cr;

            ddouble error = (sk - sg).Norm;

            return (sk, error);
        }

        private static (Complex value, ddouble error, long eval_points) UnlimitedIntegrateFiniteInterval(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order) {
            Stack<(ddouble a, ddouble b, ddouble eps)> stack = new();
            stack.Push((a, (a + b) / 2, eps));
            stack.Push(((a + b) / 2, b, eps));

            long eval_points_sum = 0;
            Complex value_sum = 0d;
            ddouble error_sum = 0d;

            while (stack.Count > 0) {
                (a, b, eps) = stack.Pop();

                (Complex value, ddouble error) = Integrate(f, c, a, b, order);

                long eval_points = 1 + 2 * (int)order;
                eval_points_sum += eval_points;

                if (!(error > eps)) {
                    value_sum += value;
                    error_sum += error;
                    continue;
                }

                ddouble h = ddouble.Ldexp(a + b, -1), eps_half = ddouble.Ldexp(eps, -1);
                stack.Push((a, h, eps_half));
                stack.Push((h, b, eps_half));
            }

            return (value_sum, error_sum, eval_points_sum);
        }

        private static (Complex value, ddouble error, long eval_points) LimitedDepthIntegrateFiniteInterval(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order, int maxdepth) {
            Debug.Assert(maxdepth >= 0);

            Stack<(ddouble a, ddouble b, ddouble eps, int depth)> stack = new();
            stack.Push((a, (a + b) / 2, eps, maxdepth));
            stack.Push(((a + b) / 2, b, eps, maxdepth));

            long eval_points_sum = 0;
            Complex value_sum = 0d;
            ddouble error_sum = 0d;

            while (stack.Count > 0) {
                (a, b, eps, int depth) = stack.Pop();

                (Complex value, ddouble error) = Integrate(f, c, a, b, order);

                long eval_points = 1 + 2 * (int)order;
                eval_points_sum += eval_points;

                if (!(error > eps) || depth <= 0) {
                    value_sum += value;
                    error_sum += error;
                    continue;
                }

                ddouble h = ddouble.Ldexp(a + b, -1), eps_half = ddouble.Ldexp(eps, -1);
                depth -= 1;
                stack.Push((a, h, eps_half, depth));
                stack.Push((h, b, eps_half, depth));
            }

            return (value_sum, error_sum, eval_points_sum);
        }

        private static (Complex value, ddouble error, long eval_points) LimitedEvalIntegrateFiniteInterval(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order, long discontinue_eval_points) {
            Debug.Assert(discontinue_eval_points >= 0);

            PriorityQueue<(ddouble a, ddouble b, ddouble eps), long> queue = new();
            queue.Enqueue((a, (a + b) / 2, eps), 0);
            queue.Enqueue(((a + b) / 2, b, eps), 0);

            long eval_points_sum = 0;
            Complex value_sum = 0d;
            ddouble error_sum = 0d;

            while (queue.Count > 0) {
                (a, b, eps) = queue.Dequeue();

                (Complex value, ddouble error) = Integrate(f, c, a, b, order);

                long eval_points = 1 + 2 * (int)order;
                eval_points_sum += eval_points;

                if (!(error > eps) || eval_points_sum > discontinue_eval_points) {
                    value_sum += value;
                    error_sum += error;
                    continue;
                }

                ddouble h = ddouble.Ldexp(a + b, -1), eps_half = ddouble.Ldexp(eps, -1);
                long priority = double.ILogB((double)error);
                queue.Enqueue((a, h, eps_half), -priority);
                queue.Enqueue((h, b, eps_half), -priority);
            }

            return (value_sum, error_sum, eval_points_sum);
        }

        private static (Complex value, ddouble error, long eval_points) LimitedDepthAndEvalIntegrateFiniteInterval(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order, int maxdepth, long discontinue_eval_points) {
            Debug.Assert(maxdepth >= 0);
            Debug.Assert(discontinue_eval_points >= 0);

            PriorityQueue<(ddouble a, ddouble b, ddouble eps, int depth), long> queue = new();
            queue.Enqueue((a, (a + b) / 2, eps, maxdepth), 0);
            queue.Enqueue(((a + b) / 2, b, eps, maxdepth), 0);

            long eval_points_sum = 0;
            Complex value_sum = 0d;
            ddouble error_sum = 0d;

            while (queue.Count > 0) {
                (a, b, eps, int depth) = queue.Dequeue();

                (Complex value, ddouble error) = Integrate(f, c, a, b, order);

                long eval_points = 1 + 2 * (int)order;
                eval_points_sum += eval_points;

                if (!(error > eps) || depth <= 0 || eval_points_sum > discontinue_eval_points) {
                    value_sum += value;
                    error_sum += error;
                    continue;
                }

                ddouble h = ddouble.Ldexp(a + b, -1), eps_half = ddouble.Ldexp(eps, -1);
                long priority = double.ILogB((double)error);
                depth -= 1;
                queue.Enqueue((a, h, eps_half, depth), -priority);
                queue.Enqueue((h, b, eps_half, depth), -priority);
            }

            return (value_sum, error_sum, eval_points_sum);
        }

        private static (Complex value, ddouble error, long eval_points) AdaptiveIntegrateFiniteInterval(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order, int maxdepth, long discontinue_eval_points) {
            if (maxdepth >= 0 && discontinue_eval_points >= 0) {
                return LimitedDepthAndEvalIntegrateFiniteInterval(f, c, a, b, eps, order, maxdepth, discontinue_eval_points);
            }
            if (maxdepth >= 0) {
                return LimitedDepthIntegrateFiniteInterval(f, c, a, b, eps, order, maxdepth);
            }
            if (discontinue_eval_points >= 0) {
                return LimitedEvalIntegrateFiniteInterval(f, c, a, b, eps, order, discontinue_eval_points);
            }

            return UnlimitedIntegrateFiniteInterval(f, c, a, b, eps, order);
        }

        public static (Complex value, ddouble error, long eval_points) AdaptiveIntegrate(Func<Complex, Complex> f, Func<ddouble, Complex> c, ddouble a, ddouble b, ddouble eps, GaussKronrodOrder order = GaussKronrodOrder.G31K63, int maxdepth = -1, long discontinue_eval_points = -1) {
            if (maxdepth < -1) {
                throw new ArgumentOutOfRangeException(nameof(maxdepth), "Invalid param. maxdepth=-1: infinite, maxdepth>=0: finite");
            }
            if (discontinue_eval_points < -1) {
                throw new ArgumentOutOfRangeException(nameof(discontinue_eval_points), "Invalid param. discontinue_eval_points=-1: infinite, discontinue_eval_points>=0: finite");
            }
            if (!(eps >= 0d)) {
                throw new ArgumentOutOfRangeException(nameof(eps), "Invalid param. eps must be nonnegative value");
            }

            if (ddouble.IsFinite(a) && ddouble.IsFinite(b)) {
                return AdaptiveIntegrateFiniteInterval(f, c, a, b, eps, order, maxdepth, discontinue_eval_points);
            }
            else {
                throw new NotImplementedException("Not supported interval. must be finite interval");
            }
        }
    }
}
