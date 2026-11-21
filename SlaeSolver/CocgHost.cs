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
using System.Runtime.CompilerServices;
using System.Diagnostics;
using MathShards.Matrices;

// МСГ для комплексных матриц
public class CocgHost : ISlaeSolver
{
    int _maxIter;
    Real _eps;

    int _n = 0; // размерность СЛАУ
    Real[] r = [];
    Real[] temp = [];
    Real[] mr = [];
    Real[] az = [];
    Real[] z = [];
    Real[] xs = []; // сглаженное решение y_j
    Real[] os = []; // сглаженная невязка o_j

    // путь к файлу лога итераций (null - не писать);
    // строка: номер итерации, исходная и сглаженная относительные невязки
    public string? IterLogPath = null;

    public CocgHost(int maxIter, Real eps)
    {
        _maxIter = maxIter;
        // TODO: уменьшение eps чтобы точность ответа былв сравнима с BicgStab
        _eps = eps;
    }

    public static ISlaeSolver Construct(int maxIter, Real eps)
        => new CocgHost(maxIter, eps);

    // Выделить память для временных массивов
    // n - длина каждого массива
    public void AllocateTemps(int n)
    {
        if (n != _n)
        {
            _n = n;

            r = new Real[_n];
            temp = new Real[_n];
            mr = new Real[_n];
            z = new Real[_n];
            az = new Real[_n];
            xs = new Real[_n];
            os = new Real[_n];
        }
    }
    
    public (Real discrep, int iter) Solve<T>(T matrix, Span<Real> b, Span<Real> x)
    where T: IMatrix
    {
        AllocateTemps(x.Length);

        var _b = b;

        var r = this.r.AsSpan();
        var m = (matrix as RowColComplexMatrix).GetDiPreconditioner();
        var mr = this.mr.AsSpan();
        var z = this.z.AsSpan();
        var az = this.az.AsSpan();
        var xs = this.xs.AsSpan();
        var os = this.os.AsSpan();

        using var log = IterLogPath == null ? null : new StreamWriter(IterLogPath);
        log?.WriteLine("# iter rr rr_smooth");
#if true
        var reporter = new Reporter();
#endif
        
        // 1.
        matrix.Mul(x, z);
        _b.CopyTo(r);
        Axpy(-1, z, r);
        // 2.
        m.Mul(r, z);

        m.Mul(r, mr);
        var mrr0 = ComplexDot(mr, r);
        var bb = Dot(b, b);

        // сглаживание невязки: y_0 = x_0, o_0 = r_0 (ф. 59)
        x.CopyTo(xs);
        r.CopyTo(os);
        var rr0 = Dot(r, r);
        log?.WriteLine($"0 {Math.Sqrt(rr0 / bb):E8} {Math.Sqrt(rr0 / bb):E8}");
        
        int iter = 0;
        for (; iter < _maxIter; iter++)
        {
            // 3.
            matrix.Mul(z, az);

            var azz = ComplexDot(az, z);
            var alpha = mrr0 / azz;
            // 4.
            ComplexAxpy(alpha, z, x);
            // 5.
            ComplexAxpy(-alpha, az, r);

            var rr = Dot(r, r);

            
            Real o2 = Dot(os, os);
            Real orr = Dot(os, r);
            Real den = o2 - 2 * orr + rr; // ||r_j - s_{j-1}||^2 >= 0
            Real eta = den > 0 ? (o2 - orr) / den : 0;
            if (eta < 0) eta = 0;
            if (eta > 1) eta = 1;
            if (eta > 0)
            {
                for (int i = 0; i < x.Length; i++)
                {
                    os[i] += eta * (r[i] - os[i]);
                    xs[i] += eta * (x[i] - xs[i]);
                }
            }
            Real os2 = Dot(os, os);
            log?.WriteLine($"{iter} {Math.Sqrt(rr / bb):E8} {Math.Sqrt(os2 / bb):E8}");
            
            
            // 6.
            m.Mul(r, mr);
            var mrr1 = ComplexDot(mr, r);
            var beta = mrr1/mrr0;
            // 7.
            ComplexScale(beta, z);
            Axpy(1, mr, z);

            mrr0 = mrr1;

            // выход по малости относительной невязки (ф. 62)
            if (Math.Sqrt(os2 / bb) < _eps)
            {
                iter++;
                break;
            }
#if true
            if (Real.IsNaN(rr)) throw new Exception("rr is NaN");
            if (reporter.ShallReport()) {
                Console.Write($"iter = {iter}, iter_rr = {Math.Sqrt(rr/bb)}");
                Console.WriteLine();
            }
#endif
        }

        // решением считается сглаженное y
        xs.CopyTo(x);

        matrix.Mul(x, z);
        _b.CopyTo(r);
        Axpy(-1, z, r);
        var rr2 = Dot(r, r);
        var discrep = Math.Sqrt(rr2 / bb);
        Console.WriteLine($"Final relative residual: {discrep}, iterations: {iter}");

        return (discrep, iter);
    }
}
