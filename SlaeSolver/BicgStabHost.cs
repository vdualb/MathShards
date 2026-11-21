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

using System.Diagnostics;
using System.Runtime.CompilerServices;
using static MathShards.SlaeSolver.Shared;

// в какой-то момент этот класс превратился в BiCGStabMkl
public class BicgStabHost : ISlaeSolver
{
    int _maxIter;
    Real _eps;

    int _n = 0; // размерность СЛАУ
    Real[] r = [];
    Real[] di_inv = [];
    Real[] y = [];
    Real[] z = [];
    Real[] ks = [];
    Real[] kt = [];
    Real[] r_hat = [];
    Real[] p = [];
    Real[] nu = [];
    Real[] h = [];
    Real[] s = [];
    Real[] t = [];
    Real[] xs = [];
    Real[] os = [];

    // Optional iteration log: iteration, raw relative residual, smoothed relative residual.
    public string? IterLogPath = null;

    public BicgStabHost(int maxIter, Real eps)
    {
        _maxIter = maxIter;
        _eps = eps;
    }

    public static ISlaeSolver Construct(int maxIter, Real eps)
        => new BicgStabHost(maxIter, eps);

    // Выделить память для временных массивов
    // n - длина каждого массива
    public void AllocateTemps(int n)
    {
        if (n != _n)
        {
            _n = n;

            r = new Real[_n];
            r_hat = new Real[_n];
            p = new Real[_n];
            nu = new Real[_n];
            h = new Real[_n];
            s = new Real[_n];
            t = new Real[_n];
            xs = new Real[_n];
            os = new Real[_n];
            di_inv = new Real[_n];
            y = new Real[_n];
            z = new Real[_n];
            ks = new Real[_n];
            kt = new Real[_n];
        }
    }

    public (Real discrep, int iter) Solve<T>(T matrix, Span<Real> b, Span<Real> x)
    where T: Matrices.Types.IMatrix
    {
        AllocateTemps(x.Length);

        var _b = b;

        var r = this.r.AsSpan();
        var r_hat = this.r_hat.AsSpan();
        var p = this.p.AsSpan();
        var nu = this.nu.AsSpan();
        var h = this.h.AsSpan();
        var s = this.s.AsSpan();
        var t = this.t.AsSpan();
        var m = matrix.GetDiPreconditioner();
        var y = this.y.AsSpan();
        var z = this.z.AsSpan();
        var ks = this.ks.AsSpan();
        var kt = this.kt.AsSpan();
        var xs = this.xs.AsSpan();
        var os = this.os.AsSpan();
        using var log = IterLogPath == null ? null : new StreamWriter(IterLogPath);
        log?.WriteLine("# iter rr rr_smooth");
#if true
        var reporter = new Reporter();
#endif
        // 1.
        matrix.Mul(x, t);
        _b.CopyTo(r);
        Axpy(-1, t, r);
        // 2.
        r.CopyTo(r_hat);
        // 3.
        Real pp = Dot(r, r); // r_hat * r
        Real bb = Dot(b, b);
        x.CopyTo(xs);
        r.CopyTo(os);
        Real rr = Dot(r, r);
        log?.WriteLine($"0 {Math.Sqrt(rr / bb):E8} {Math.Sqrt(rr / bb):E8}");
        // 4.
        r.CopyTo(p);

        int iter = 0;
        for (; iter < _maxIter; iter++)
        {
            // 1.
            m.Mul(p, y);

            // 2.
            matrix.Mul(y, nu);

            // 3.
            Real rnu = Dot(r_hat, nu);
            Real alpha = pp / rnu;

            // 4.
            x.CopyTo(h);
            Axpy(alpha, y, h);
            // BLAS.axpy(_n, alpha, y, h);

            // 5.
            r.CopyTo(s);
            Axpy(-alpha, nu, s);
            // BLAS.axpy(_n, -alpha, nu, s);

            // 6.
            /// сглаживание невязки?

            ///
            Real ss = Dot(s, s);
            if (Math.Sqrt(ss / bb) < _eps)
            {
                h.CopyTo(x);
                UpdateSmoothed(h, s, xs, os, ss);
                log?.WriteLine($"{iter} {Math.Sqrt(ss / bb):E8} {Math.Sqrt(Dot(os, os) / bb):E8}");
                iter++;
                break;
            }

            // 7.
            m.Mul(s, z);

            // 8.
            matrix.Mul(z, t);

            // 9.
            Real ts = Dot(s, t);
            Real tt = Dot(t, t);
            Real w = ts / tt;

            // 10.
            h.CopyTo(x);
            Axpy(w, z, x);
            // BLAS.axpy(_n, w, z, _x);

            // 11.
            s.CopyTo(r);
            Axpy(-w, t, r);
            // BLAS.axpy(_n, -w, t, r);

            // 12.
            rr = Dot(r, r);
            UpdateSmoothed(x, r, xs, os, rr);
            log?.WriteLine($"{iter} {Math.Sqrt(rr / bb):E8} {Math.Sqrt(Dot(os, os) / bb):E8}");
            if (Math.Sqrt(rr / bb) < _eps)
            {
                iter++;
                break;
            }

#if true
            if (Real.IsNaN(rr)) throw new Exception("rr is NaN");
            if (reporter.ShallReport()) {
                Console.WriteLine($"iter = {iter}, iter_rr = {rr}");
            }
#endif

            // 13-14
            Real pp1 = Dot(r, r_hat);
            Real beta = (pp1 / pp) * (alpha / w);

            // 15.
            Axpy(-w, nu, p);
            // BLAS.axpy(_n, -w, nu, p);
            Scale(beta, p);
            // BLAS.scal(_n, beta, p);
            // BLAS.axpy(_n, 1, r, p);
            Axpy(1, r, p);

            pp = pp1;
        }

        // xs.CopyTo(x);
        matrix.Mul(x, t);
        _b.CopyTo(r);
        Axpy(-1, t, r);
        rr = Dot(r, r);
        Real discrep = Math.Sqrt(rr / bb);
        Console.WriteLine($"Final relative residual: {discrep}, iterations: {iter}");

        return (discrep, iter);
    }

    static void UpdateSmoothed(ReadOnlySpan<Real> x, ReadOnlySpan<Real> r,
        Span<Real> xs, Span<Real> os, Real rr)
    {
        Real o2 = Dot(os, os);
        Real eta = 0;
        if (rr < o2)
        {
            Real orr = Dot(os, r);
            Real den = o2 - 2 * orr + rr;
            if (den > 0) eta = Math.Min(1, (o2 - orr) / den);
        }

        for (int i = 0; i < x.Length; i++)
        {
            xs[i] += eta * (x[i] - xs[i]);
            os[i] += eta * (r[i] - os[i]);
        }
    }
}
