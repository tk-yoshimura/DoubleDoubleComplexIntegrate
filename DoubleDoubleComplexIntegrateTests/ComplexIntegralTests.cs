using DoubleDoubleComplexIntegrate;
using DoubleDoubleComplex;
using DoubleDouble;

namespace DoubleDoubleComplexIntegrateTest {
    [TestClass()]
    public class ComplexIntegralTests {
        [TestMethod()]
        public void AdaptiveIntegrateTest1() {
            Complex c = ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (t, t), 0, 1, eps: 1e-28, discontinue_eval_points: 1024).value;

            Console.WriteLine(c);

            Assert.AreEqual(-2d / 3d, (double)c.R, 1e-14);
            Assert.AreEqual(2d / 3d, (double)c.I, 1e-14);
        }

        [TestMethod()]
        public void AdaptiveIntegrateTest2() {
            Complex c1 = ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (t, 0), 0, 1, eps: 1e-28, discontinue_eval_points: 1024).value;
            Complex c2 = ComplexIntegral.AdaptiveIntegrate(z => z * z, t => (1, t), 0, 1, eps: 1e-28, discontinue_eval_points: 1024).value;

            Complex c = c1 + c2;

            Console.WriteLine(c1);
            Console.WriteLine(c2);

            Console.WriteLine(c);

            Assert.AreEqual(1d / 3d, (double)c1.R, 1e-14);
            Assert.AreEqual(0, (double)c1.I, 1e-14);

            Assert.AreEqual(-2d / 3d, (double)c.R, 1e-14);
            Assert.AreEqual(2d / 3d, (double)c.I, 1e-14);
        }

        [TestMethod()]
        public void AdaptiveIntegrateTest3() {
            Complex c = ComplexIntegral.AdaptiveIntegrate(z => 1 / z, theta => Complex.Exp((0, theta)), 0, 2 * ddouble.Pi, eps: 1e-28, discontinue_eval_points: 1024).value;

            Console.WriteLine(c);

            Assert.AreEqual(0, (double)c.R, 1e-14);
            Assert.AreEqual(2 * double.Pi, (double)c.I, 1e-14);
        }
    }
}