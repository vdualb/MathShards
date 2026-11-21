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

using static System.Linq.Enumerable;

namespace MathShards.Matrices;
using Types;

// holds an LDL^T factorization: D in Di, unit lower triangle L in (Ig, Jg, LElems)
// Mul solves L*D*L^T * res = vec, i.e. res = L^-T D^-1 L^-1 * vec
public class RowColSymPreconditioner : ILinearOperator
{
    public Real[] Di = [];
    public Real[] LElems = [];
    public int[] Ig = [0];
    public int[] Jg = [];

    public int Size => Di.Length;
    
    public RowColSymPreconditioner(
        int[] _Ig,
        int[] _Jg,
        Real[] _Di,
        Real[] _LElems
    ) {
        Di = _Di;
        LElems = _LElems;
        Ig = _Ig;
        Jg = _Jg;
    }
    
    public SparkAlgos.Types.IMatrix GetComputeMatrix()
    {
        throw new NotImplementedException();
    }
    
    public unsafe void Mul(ReadOnlySpan<Real> vec, Span<Real> res)
    {
#if HOST_PARALLEL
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
        // for LDL^T*res = vec, find res
        // res = L^-T D^-1 L^-1 * vec

        if (vec.Length != Size) throw new ArgumentException("vec.Length != this.Size");

        vec.CopyTo(res);

        // forward substitution: L*y = vec, in place
        for (int i = 0; i < Size; i++) {
            int k0 = Ig[i];
            int k1 = Ig[i + 1];
            for (int k = k0; k < k1; k++) {
                int j = Jg[k];
                res[i] -= LElems[k] * res[j];
            }
        }

        // y = D^-1 * y
        for (int i = 0; i < Size; i++) {
            res[i] /= Di[i];
        }
        
        // backward substitution: L^T*x = y, in place
        for (int i = Size-1; i >= 0; i--)
        {
            int k0 = Ig[i];
            int k1 = Ig[i + 1];
            for (int k = k0; k < k1; k++){
                int j = Jg[k];
                res[j] -= LElems[k] * res[i];
            }
        }
#endif
    }
}
