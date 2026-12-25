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

#define HOST_PARALLEL
using System.Collections.Concurrent;

namespace MathShards.Matrices;

using Types;

// Плотная матрица. Хранится построчно: элемент (i, j) находится в Data[i * Size + j]
public class DenseMatrix : IMatrix
{
    public Real[] Data = [];
    public int Size { get; set; } = 0;

    public DenseMatrix()
    {

    }

    public DenseMatrix(Real[] data, int size)
    {
        if (data.Length != size * size)
        {
            throw new ArgumentException("Длина массива данных не совпадает с размером матрицы");
        }

        Data = data;
        Size = size;
    }

    public ILinearOperator GetDiPreconditioner()
    {
        var invDi = new Real[Size];
        for (int i = 0; i < Size; i++)
        {
            invDi[i] = 1 / Data[i * Size + i];
        }

        return new DiPreconditioner(invDi);
    }

    public SparkAlgos.Types.IMatrix GetComputeMatrix()
    {
        return new SparkAlgos.Matrices.DenseMatrix(new()
        {
            Data = Data,
            N = Size,
        });
    }

    public IEnumerable<Real> FlatNonZero()
    {
        foreach (var elem in Data)
        {
            if (elem != 0)
            {
                yield return elem;
            }
        }
    }

    public unsafe void Mul(ReadOnlySpan<Real> vec, Span<Real> res)
    {
        if (vec.Length != Size || res.Length != Size)
        {
            throw new ArgumentException("Неверная длина вектора");
        }

        if (Size == 0)
        {
            return;
        }

#if HOST_PARALLEL
        var partitioner = Partitioner.Create(0, Size);
        fixed (Real* _p_data = Data)
        fixed (Real* _p_v = vec)
        fixed (Real* _p_res = res)
        {
            var p_data = _p_data;
            var p_v = _p_v;
            var p_res = _p_res;
            Parallel.ForEach(partitioner, (range, state) =>
            {
                for (var i = range.Item1; i < range.Item2; i++)
                {
                    var row = p_data + i * Size;
                    Real dot = 0;
                    for (var j = 0; j < Size; j++)
                    {
                        dot += row[j] * p_v[j];
                    }
                    p_res[i] = dot;
                }
            });
        }
#else
        fixed (Real* _p_data = Data)
        fixed (Real* _p_v = vec)
        fixed (Real* _p_res = res)
        {
            var p_data = _p_data;
            var p_v = _p_v;
            var p_res = _p_res;
            for (int i = 0; i < Size; i++)
            {
                var row = p_data + i * Size;
                Real dot = 0;
                for (int j = 0; j < Size; j++)
                {
                    dot += row[j] * p_v[j];
                }
                p_res[i] = dot;
            }
        }
#endif
    }

    class DiPreconditioner : ILinearOperator
    {
        readonly Real[] _invDi;

        public DiPreconditioner(Real[] invDi)
        {
            _invDi = invDi;
        }

        public void Mul(ReadOnlySpan<Real> vec, Span<Real> res)
        {
            for (int i = 0; i < _invDi.Length; i++)
            {
                res[i] = vec[i] * _invDi[i];
            }
        }
    }
}
