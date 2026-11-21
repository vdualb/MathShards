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

public class RowColSymMatrix : IMatrix
{
    public Real[] Di = [];
    public Real[] LElems = [];
    public int[] Ig = [0];
    public int[] Jg = [];

    public int Size => Di.Length;

    public ILinearOperator GetDiPreconditioner() {
        var res = new RowColSymPreconditioner(
            new int [Ig.Length],
            [],
            [..Di],
            []
        );

        foreach (int i in Range(0, Size)) {
            res.Di[i] = 1 / res.Di[i];
        }

        return res;
    }
    
    public RowColSymMatrix(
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

    public IEnumerable<Real> FlatNonZero()
    {
        throw new NotImplementedException();
    }

    static void DecomposeLDLT(RowColSymPreconditioner res) {
        
        // ai итератор по строкам
        foreach (int ai in Range(0, res.Size)) {
            int al0 = res.Ig[ai];
            int al1 = res.Ig[ai + 1];

            Real sum_diag = 0;
            // al итератор внутри нижней строки
            for (int al = al0; al < al1; al++) {
                int alj = res.Jg[al];
    
                int au0 = res.Ig[alj];   // начало верхней строки
                int au1 = res.Ig[alj+1]; // конец

                int kl = al0;
                int ku = au0;
                
                Real sum_col = 0;
                for (;kl < al && ku < au1;) {
                    int kj = res.Jg[kl];
                    int ki = res.Jg[ku];

                    if (kj == ki) {                        
                        sum_col += res.LElems[kl] * res.Di[kj] * res.LElems[ku];
                        kl++;
                        ku++;
                    } else if (kj < ki) {
                        kl++;
                    } else {
                        ku++;
                    }
                }

                Real djj = res.Di[res.Jg[al]];
                res.LElems[al] = (res.LElems[al] - sum_col) / djj;
    
                sum_diag += res.LElems[al] * res.LElems[al] * djj;
            }

            res.Di[ai] -= sum_diag;
        }
    }

    public ILinearOperator GetLDLTPreconditioner()
    {
        var res = new RowColSymPreconditioner(
            [..Ig],
            [..Jg],
            [..Di],
            [..LElems]
        );
        DecomposeLDLT(res);
        return res;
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
        // lower and diag
        for (int i = 0; i < Di.Length; i++)
        {
            var dot = Di[i] * vec[i];
            for (int j = Ig[i]; j < Ig[i + 1]; j++)
            {
                int a = Jg[j];
                dot += LElems[j] * vec[a];
            }
            res[i] = dot;
        }
        // upper
        for (int i = 0; i < Di.Length; i++) {
            for (int j = Ig[i]; j < Ig[i + 1]; j++)
            {
                int a = Jg[j];
                res[a] += LElems[j] * vec[i];
            }
        }
#endif
    }
}
