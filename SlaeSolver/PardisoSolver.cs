/*
MathShards
Copyright (C) 2025 Afonin Anton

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

namespace MathShards.SlaeSolver;

using static MathShards.SlaeSolver.Shared;
using Matrices.Types;
using System.Numerics;
using Quasar.Native;
using System.Diagnostics;

// Прямой решатель на базе PARDISO
public class PardisoSolver : ISlaeSolver
{
    int _n = 0; // размерность СЛАУ

    public PardisoSolver(int maxIter, Real eps)
    {
    }

    public static ISlaeSolver Construct(int maxIter, Real eps)
        => new PardisoSolver(maxIter, eps);

    // Выделить память для временных массивов
    // n - длина каждого массива
    public void AllocateTemps(int n)
    {
        _n = n;
    }

    // комплексный вектор хранится как пары вещественных чисел (u, v)
    static Complex[] ToComplex(ReadOnlySpan<Real> src)
    {
        var res = new Complex[src.Length / 2];
        for (int i = 0; i < res.Length; i++)
        {
            res[i] = new(src[2 * i], src[2 * i + 1]);
        }
        return res;
    }

    static void FromComplex(ReadOnlySpan<Complex> src, Span<Real> dst)
    {
        for (int i = 0; i < src.Length; i++)
        {
            dst[2 * i] = src[i].Real;
            dst[2 * i + 1] = src[i].Imaginary;
        }
    }

    public (Real discrep, int iter) Solve<T>(T matrix, Span<Real> b, Span<Real> x)
    where T: IMatrix
    {
        return matrix switch
        {
            Matrices.RowColComplexMatrix m => SolveComplex(m, b, x),
            Matrices.CSRMatrix m => SolveReal(m, b, x),
            _ => throw new ArgumentException("Unsupported matrix type"),
        };
    }

    (Real discrep, int iter) SolveReal(Matrices.CSRMatrix m, Span<Real> b, Span<Real> x)
    {
        _n = x.Length;

        var ptr = new IntPtr[64];
        var perm = new long[_n];
        var iparm = new long[64];
        iparm[0] = 1;
        iparm[34] = 1;
        iparm[59] = 1;

        long error = 0;

        Pardiso.pardiso(
            pt: ptr, maxfct: 1, mnum: 1,
            mtype: -2, // real and symmetric indefinite
            phase: 13,
            n: _n, a: m.Elems, ia: m.Ia, ja: m.Ja,
            perm: perm, nrhs: 1, iparm: iparm, msglvl: 1,
            b: b, x: x, error: out error
        );

        Console.WriteLine($"Error: {error}");

        // FIXME: SlaeSolver assumes iterative solvers
        return (default, default);
    }

    (Real discrep, int iter) SolveComplex(Matrices.RowColComplexMatrix m, Span<Real> b, Span<Real> x)
    {
        var sw = Stopwatch.StartNew();
        
        _n = x.Length;
        var nb = _n / 2;

        // PARDISO для симметричных матриц использует верхний треугольник в CSR3.
        var (ia, ja, a) = m.ToPardisoComplexCsr();

        var bc = ToComplex(b);
        var xc = new Complex[nb];

        var ptr = new IntPtr[64];
        var perm = new long[nb];
        var iparm = new long[64];
        
        Trace.WriteLine($"ToPardisoComplexCsr: {sw.ElapsedMilliseconds}ms");
        sw.Restart();
        
        Pardiso.pardisoinit(ptr, 6, iparm);
        iparm[17] = 1; // заполняет iparm[14..16] о памяти
        iparm[34] = 1; // нулевая индексация
        iparm[59] = 1;

        long error = 0;
        
        
        Pardiso.pardiso<Complex>(
            pt: ptr, maxfct: 1, mnum: 1,
            mtype: 6, // complex symmetric
            phase: 13,
            n: nb, a: a, ia: ia, ja: ja,
            perm: perm, nrhs: 1, iparm: iparm, msglvl: 1,
            b: bc, x: xc, error: out error
        );

        Console.WriteLine($"Error: {error}");
        Console.WriteLine($"Memory: peak in-core {iparm[14]}KB, OOC total {iparm[15]}KB, OOC core {iparm[16]}KB");

        // освобождение памяти, занятой факторизацией
        Pardiso.pardiso<Complex>(
            pt: ptr, maxfct: 1, mnum: 1,
            mtype: 6,
            phase: -1,
            n: nb, a: a, ia: ia, ja: ja,
            perm: perm, nrhs: 1, iparm: iparm, msglvl: 1,
            b: bc, x: xc, error: out error
        );
        
        Trace.WriteLine($"Pardiso time: {sw.ElapsedMilliseconds}ms");

        FromComplex(xc, x);

        var r = new Real[_n];
        m.Mul(x, r);
        Real rr = 0, bb = 0;
        for (int i = 0; i < _n; i++)
        {
            var t = r[i] - b[i];
            rr += t * t;
            bb += b[i] * b[i];
        }
        var discrep = Math.Sqrt(rr / bb);
        Console.WriteLine($"Pardiso Discrep: {discrep}");

        return (discrep, 1);
    }
}
