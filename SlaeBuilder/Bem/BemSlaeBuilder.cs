/*
MathShards
Copyright (C) 2026 Afonin Anton

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

namespace MathShards.SlaeBuilder.Bem;

using System.Diagnostics;

using MathShards.Matrices;
using MathShards.SlaeSolver;
using MathShards.TelmaCore;
using SparkAlgos.SlaeSolver;
using static MathShards.Quadrature.Gauss;

// МГЭ для задачи Дирихле:
// V gamma_1 u = K^ gamma_0 u, K^ = 1/2 M + K.
// След Дирихле задан в узлах, след Неймана ищется кусочно-постоянным
// на элементах.
// Базисы: psi - линейный, phi - константа.
public class BemSlaeBuilder
{
    readonly BoundaryMesh _mesh;
    readonly int _n; // число элементов = размер системы

    public BemSlaeBuilder(BoundaryMesh mesh)
    {
        _mesh = mesh;
        _n = mesh.ElementCount;
    }

    /// <summary>
    /// Сборка и решение задачи Дирихле.
    /// g - след Дирихле в узлах контура (узел i - начало элемента i).
    /// Возвращает коэффициенты p кусочно-постоянного следа Неймана.
    /// </summary>
    public Real[] SolveDirichlet(Real[] g, int maxIter = 10000, Real eps = 1e-12)
    {
        if (g.Length != _n)
        {
            throw new ArgumentException("Длина g должна совпадать с числом узлов");
        }

        var sw = Stopwatch.StartNew();
        var (v, kHat) = AssembleMatrices();
        Trace.WriteLine($"BEM assemble: {sw.ElapsedMilliseconds}ms");

        sw.Restart();
        // правая часть: f = K^ q, q_k = g_k
        var f = new Real[_n];
        kHat.Mul(g, f);
        Trace.WriteLine($"BEM hat K * g: {sw.ElapsedMilliseconds}ms");

        sw.Restart();
        // V симметрична и положительно определена
        var solver = new CgmOCL(maxIter, eps);
        var x0 = new Real[_n];
        var (discrep, iter) = solver.Solve(v.GetComputeMatrix(), f, x0);
        Trace.WriteLine($"BEM solve: {sw.ElapsedMilliseconds}ms, iter={iter}, discrep={discrep}");

        return x0;
    }

    /// <summary>
    /// Сборка матриц V (n x n) и hat K = 1/2 M + K (n x n):
    /// V_ij = int_{Gamma_i} (V phi_j)(y) dGamma,
    /// K_ij = int_{Gamma_i} (K psi_j)(y) dGamma,
    /// M_ij = int_{Gamma_i} psi_j(y) dGamma.
    /// </summary>
    public (DenseMatrix V, DenseMatrix KHat) AssembleMatrices()
    {
        var vData = new Real[_n * _n];
        var kHatData = new Real[_n * _n];

        for (int i = 0; i < _n; i++)
        {
            var hI = _mesh.Length(i);
            var nextI = (i + 1) % _n;

            for (int j = 0; j < _n; j++)
            {
                var prevJ = (j - 1 + _n) % _n;

                Real vSum = 0;
                Real kSum = 0;

                // квадратура Гаусса по тестовому элементу i (внешний интеграл)
                foreach (var node in Get1DOrder5().Nodes)
                {
                    var sY = hI * (node.Point + 1) / 2;
                    var y = _mesh.Point(i, sY);

                    // Треугольная функция psi_j живёт на элементах j и j-1:
                    // на элементе j (узел j - начало): (1, 0),
                    // на элементе j-1 (узел j - конец): (0, 1)
                    kSum += node.Weight * (
                        ElementKernel(j, y, 1, 0) +
                        ElementKernel(prevJ, y, 0, 1)
                    );
                    // phi_j - константа 1 на своём элементе
                    vSum += node.Weight * ElementKernelS(j, y);
                }

                var weight = hI / 2;
                var mIJ = j == i || j == nextI ? hI / 2 : 0;

                vData[i * _n + j] = vSum * weight;
                kHatData[i * _n + j] = kSum * weight + 0.5 * mIJ;
            }
        }

        var v = new DenseMatrix(vData, _n);
        var kHat = new DenseMatrix(kHatData, _n);
        return (v, kHat);
    }

    // int_{Gamma_e} gamma_1 U*(x, y) phi(s) ds, phi линейна с узлами (phi0, phi1)
    Real ElementKernel(int e, PairReal y, Real phi0, Real phi1)
    {
        var rel = y - _mesh.Nodes[e];
        var sYe = rel * _mesh.Tau(e);
        var de = rel * _mesh.Normal(e);
        return ElementIntegrals.DoubleLayer(sYe, de, _mesh.Length(e), phi0, phi1);
    }

    // int_{Gamma_e} U*(x, y) ds (phi_j = 1 на своём элементе)
    Real ElementKernelS(int e, PairReal y)
    {
        var rel = y - _mesh.Nodes[e];
        var sYe = rel * _mesh.Tau(e);
        var de = rel * _mesh.Normal(e);
        return ElementIntegrals.SingleLayer(sYe, de, _mesh.Length(e), 1, 1);
    }

    /// <summary>
    /// Вычисление решения во внутренней точке по интегральному представлению
    /// (раздел "Вычисление решения внутри области"):
    /// u(y) = sum_i p_i int_{Gamma} U*(x, y) phi_i dGamma
    ///      - sum_k q_k int_{Gamma} gamma_1 U*(x, y) psi_k dGamma.
    /// p - коэффициенты кусочно-постоянного следа Неймана (результат SolveDirichlet),
    /// q - коэффициенты линейного следа Дирихле (значения в узлах).
    /// </summary>
    public Real EvaluateAtPoint(PairReal y, Real[] p, Real[] q)
    {
        if (p.Length != _n || q.Length != _n)
        {
            throw new ArgumentException("Длины p и q должны совпадать с числом элементов");
        }

        Real single = 0;
        for (int j = 0; j < _n; j++)
        {
            single += p[j] * ElementKernelS(j, y);
        }

        Real doubleLayer = 0;
        for (int k = 0; k < _n; k++)
        {
            // psi_k живёт на элементах k и k-1:
            // на элементе k (узел k - начало): (1, 0),
            // на элементе k-1 (узел k - конец): (0, 1)
            doubleLayer += q[k] * (
                ElementKernel(k, y, 1, 0) +
                ElementKernel((k - 1 + _n) % _n, y, 0, 1)
            );
        }

        return single - doubleLayer;
    }
}
