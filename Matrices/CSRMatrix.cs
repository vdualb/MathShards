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

#define HOST_PARALLEL
using System.Collections.Concurrent;

namespace MathShards.Matrices;

using Types;

// обычный CSR3: диагональ хранится внутри Elems, формат совместим с PARDISO
public class CSRMatrix : IMatrix
{
    public Real[] Elems = [];
    // public ArrayWrapper<Real> Elems = new(0);
    // public ArrayWrapper<Real> Di = new(0);
    public long[] Ia = [0];
    public long[] Ja = [];
    // public ArrayWrapper<long> Ia = new(1, 0);
    // public ArrayWrapper<long> Ja = new(0);

    public int Size => Ia.Length-1;

    public ILinearOperator GetDiPreconditioner() => throw new NotImplementedException();

    public CSRMatrix(Span<long> ia, Span<long> ja, Span<Real> elems) {
        Ia = ia.ToArray();
        Ja = ja.ToArray();
        Elems = elems.ToArray();
    }

    public SparkAlgos.Types.IMatrix GetComputeMatrix() => GetComputeMatrix(complexBlocks: false);

    public SparkAlgos.Matrices.CSRMatrix GetComputeMatrix(bool complexBlocks)
    {
        var ia = new int[Ia.Length];
        var ja = new int[Ja.Length];
        for (int i = 0; i < ia.Length; i++) ia[i] = checked((int)Ia[i]);
        for (int i = 0; i < ja.Length; i++) ja[i] = checked((int)Ja[i]);
        return new SparkAlgos.Matrices.CSRMatrix(ia, ja, Elems, complexBlocks);
    }

    public IEnumerable<Real> FlatNonZero()
    {
        for (int a = 0; a < Elems.Length; a++)
        {
            if (Elems[a] != 0) yield return Elems[a];
        }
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
                for (var i = range.Item1; i < range.Item2; i++)
                {
                    var start = Ia[i];
                    var stop = Ia[i + 1];
                    Real dot = 0;
                    for (var a = start; a < stop; a++)
                    {
                        dot += Elems[a] * p_v[Ja[a]];
                    }
                    p_res[i] = dot;
                }
            });
        }
#else
        fixed(Real* p_v = vec)
        fixed(Real* p_res = res)
        for (int i = 0; i < Ia.Length - 1; i++)
        {
            int start = Ia[i];
            int stop = Ia[i + 1];
            Real dot = 0;
            for (int a = start; a < stop; a++)
            {
                dot += Elems[a] * p_v[Ja[a]];
            }
            p_res[i] = dot;
        }
#endif
    }

    public unsafe void LMul(ReadOnlySpan<Real> vec, Span<Real> res)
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
                for (var i = range.Item1; i < range.Item2; i++)
                {
                    var start = Ia[i];
                    var stop = Ia[i + 1];
                    Real dot = 0;
                    for (var a = start; a < stop && Ja[a] <= i; a++)
                    {
                        dot += Elems[a] * p_v[Ja[a]];
                    }
                    p_res[i] = dot;
                }
            });
        }
#else
        fixed(Real* p_v = vec)
        fixed(Real* p_res = res)
        for (int i = 0; i < Ia.Length - 1; i++)
        {
            int start = Ia[i];
            int stop = Ia[i + 1];
            Real dot = 0;
            for (int a = start; a < stop && Ja[a] <= i; a++)
            {
                dot += Elems[a] * p_v[Ja[a]];
            }
            p_res[i] = dot;
        }
#endif
    }

    public unsafe void UMul(ReadOnlySpan<Real> vec, Span<Real> res)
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
                for (var i = range.Item1; i < range.Item2; i++)
                {
                    var start = Ia[i];
                    var stop = Ia[i + 1];
                    Real dot = 0;
                    for (var a = start; a < stop; a++)
                    {
                        if (Ja[a] >= i)
                        {
                            dot += Elems[a] * p_v[Ja[a]];
                        }
                    }
                    p_res[i] = dot;
                }
            });
        }
#else
        fixed(Real* p_v = vec)
        fixed(Real* p_res = res)
        for (int i = 0; i < Ia.Length - 1; i++)
        {
            int start = Ia[i];
            int stop = Ia[i + 1];
            Real dot = 0;
            for (int a = start; a < stop; a++)
            {
                if (Ja[a] >= i)
                {
                    dot += Elems[a] * p_v[Ja[a]];
                }
            }
            p_res[i] = dot;
        }
#endif
    }

    public void InvLMul(Span<Real> inOut)
    {
        for (var i = 0; i < Ia.Length - 1; i++)
        {
            var start = Ia[i];
            var stop = Ia[i + 1];
            long da = start;
            while (Ja[da] < i) da++;
            Real dot = 0;
            for (var a = start; a < da; a++)
            {
                dot += Elems[a] * inOut[(int)Ja[a]];
            }
            inOut[i] -= dot;
            inOut[i] /= Elems[da];
        }
    }

    public void InvUMul(Span<Real> inOut)
    {
        for (var i = Size - 1; i >= 0; i--)
        {
            var start = Ia[i];
            var stop = Ia[i + 1];
            long da = stop - 1;
            while (Ja[da] > i) da--;
            Real dot = 0;
            for (var a = da + 1; a < stop; a++)
            {
                dot += Elems[a] * inOut[(int)Ja[a]];
            }
            inOut[i] -= dot;
            inOut[i] /= Elems[da];
        }
    }
}
