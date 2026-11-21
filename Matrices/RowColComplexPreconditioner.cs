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

// #define HOST_PARALLEL
using System.Collections.Concurrent;

namespace MathShards.Matrices;

using System.Numerics;
using Types;

using static System.Linq.Enumerable;

// symmetric sparse block matrix
// contains such blocks
// [[p, -c]
//  [c , p]]
// or
// [[p,  0]
//  [0 , p]]
public class RowColComplexPreconditioner : ILinearOperator
{
    public int[] Idi = [0];
    public Real[] Ddi = [];
    public int[] Ig = [0];
    public int[] Jg = [];
    public int[] Ijg = [0];
    public Real[] Gg = [];

    // размер в строах или столбцах чисел типа Real!
    // не блоках
    public int Size => (Idi.Length - 1) * 2;

    static void MulBlock(ReadOnlySpan<Real> b, int k, ReadOnlySpan<Real> x, Span<Real> y) {
        if (k == 1)
        {
            y[0] += b[0]*x[0];
            y[1] += b[0]*x[1];
        }
        else /* k == 2 */
        {
            y[0] += b[0]*x[0]-b[1]*x[1];
            y[1] += b[1]*x[0]+b[0]*x[1];
        }
    }
    
    public unsafe void Mul(ReadOnlySpan<Real> vec, Span<Real> res)
    {
#if HOST_PARALLEL
        throw new NotImplementedException();
        var partitioner = Partitioner.Create(0, Ia.Length - 1);
        fixed (Real* _p_v = vec)
        fixed (Real* _p_res = res)
        {
            var p_v = _p_v;
            var p_res = _p_res;
            Parallel.ForEach(partitioner, (range, state) =>
            {
                for (int i = range.Item1; i < range.Item2; i++)
                {
                    int start = Ia[i];
                    int stop = Ia[i + 1];
                    Real dot = Di[i] * p_v[i];
                    for (int a = start; a < stop; a++)
                    {
                        dot += Elems[a] * p_v[Ja[a]];
                    }
                    p_res[i] = dot;
                }
            });
        }
#else
        // for LDL^T*res = vec find res
        // res = L^-T D^-1 L^-1 * vec

        if (vec.Length != Size) throw new ArgumentException("vec.Length != this.Size");

        int k = 2; // размер блока
        int Nb = Size / 2; // кол-во блочных строк

        vec.CopyTo(res);

        // forward substitution: L*y = vec, unit diagonal, in place
        for (int i = 0; i < Nb; i++)
        {
            var ib = k * i;
            for (int j = Ig[i]; j < Ig[i + 1]; j++)
            {
                var jb = k * Jg[j];
                int ij = Ijg[j];
                int w = Ijg[j + 1] - ij;

                Real l0 = Gg[ij];
                Real l1 = w == 2 ? Gg[ij + 1] : 0;
                
                Real x0 = res[jb];
                Real x1 = res[jb + 1];
                res[ib]     -= l0 * x0 - l1 * x1;
                res[ib + 1] -= l1 * x0 + l0 * x1;
            }
        }
        
        // y = D^-1 * y, blockwise
        for (int i = 0; i < Nb; i++)
        {
            var ib = k * i;
            int i0 = Idi[i];
            int w = Idi[i + 1] - i0;
            if (w == 1)
            {
                Real p = Ddi[i0];
                res[ib] /= p;
                res[ib + 1] /= p;
            }
            else
            {
                // (p + i*c)^-1 = (p - i*c) / (p^2 + c^2)
                Real p = Ddi[i0];
                Real c = Ddi[i0 + 1];
                Real d = p * p + c * c;
                Real x0 = res[ib];
                Real x1 = res[ib + 1];
                res[ib]     = (p * x0 + c * x1) / d;
                res[ib + 1] = (p * x1 - c * x0) / d;
            }
        }

        // backward substitution: L^T*x = y, in place
        // complex-symmetric: (L^T)_ji is the same complex number L_ij, so the
        // stored block is applied as-is, without conjugation
        for (int i = Nb - 1; i >= 0; i--)
        {
            var ib = k * i;
            Real x0 = res[ib];
            Real x1 = res[ib + 1];
            for (int j = Ig[i]; j < Ig[i + 1]; j++)
            {
                var jb = k * Jg[j];
                int ij = Ijg[j];
                int w = Ijg[j + 1] - ij;
                Real p = Gg[ij];
                Real c = w == 2 ? Gg[ij + 1] : 0;
                res[jb]     -= p * x0 - c * x1;
                res[jb + 1] -= c * x0 + p * x1;
            }
        }
#endif
    }

}
