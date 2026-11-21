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
public class RowColComplexMatrix : IMatrix
{
    public int[] Idi = [0];
    public Real[] Ddi = [];
    public int[] Ig = [0];
    public int[] Jg = [];
    public int[] Ijg = [0];
    public Real[] Gg = [];

#if HOST_PARALLEL
    int[]? _mulRowOffsets;
    int[]? _mulColumns;
    int[]? _mulBlocks;
#endif

    // размер в строах или столбцах чисел типа Real!
    // не блоках
    public int Size => (Idi.Length - 1) * 2;
    public ReadOnlySpan<Real> Di
    {
        get
        {
            var res = new Real[Size];

            for (int i = 0; i < Idi.Length - 1; i++)
            {
                int k = i * 2;

                res[k] = Ddi[Idi[i]];
                res[k + 1] = Ddi[Idi[i]];
            }

            return res;
        }
    }

    public ILinearOperator GetDiPreconditioner() {
        var res = new RowColComplexMatrix {
            Idi = [..Idi],
            Ddi = [..Ddi],
            Ig = new int[Ig.Length],
        };

        for (int i = 0; i < res.Idi.Length - 1; i++) {
            int i0 = res.Idi[i];
            int i1 = res.Idi[i + 1];
            int k = i1 - i0;
            if (k == 1) {
                Real x = res.Ddi[i0];
                res.Ddi[i0] = 1 / x;
            } else { // k == 2
                Real x = res.Ddi[i0];
                Real y = res.Ddi[i0 + 1];
                Real d = x*x + y*y;
                res.Ddi[i0]   =  x/d;
                res.Ddi[i0+1] = -y/d;
            }
        }
        
        return res;
    }

    // i - индекс в массиве ijg, с которого начинается число
    static Complex ComplexFromBlock(ReadOnlySpan<Real> gg, ReadOnlySpan<int> ijg, int i)
    {
        int k = ijg[i + 1] - ijg[i];
        int ij0 = ijg[i];
        if (k == 1)
        {
            return new(gg[ij0], 0);
        }
        else /* k == 2 */
        {
            return new(gg[ij0], gg[ij0+1]);
        }
    }

    static void WriteComplex(Span<Real> gg, ReadOnlySpan<int> ijg, int i, Complex value)
    {
        int k = ijg[i + 1] - ijg[i];
        int ij0 = ijg[i];
        if (k == 1)
        {
            gg[ij0] = value.Real;
        }
        else /* k == 2 */
        {
            gg[ij0] = value.Real;
            gg[ij0+1] = value.Imaginary;
        }
    }

    static void DecomposeLDLT(RowColComplexPreconditioner res) {
        Complex sum_diag;
        Complex sum_col;
        
        // ai итератор по строкам
        foreach (int ai in Range(0, res.Size/2)) {
            int al0 = res.Ig[ai];
            int al1 = res.Ig[ai + 1];
            sum_diag = 0;

            // al итератор внутри нижней строки
            for (int al = al0; al < al1; al++) {
                int alj = res.Jg[al];
    
                int au0 = res.Ig[alj];   // начало верхней строки
                int au1 = res.Ig[alj+1]; // конец

                int kl = al0;
                int ku = au0;
                
                sum_col = 0;
                for (;kl < al && ku < au1;) {
                    int kj = res.Jg[kl];
                    int ki = res.Jg[ku];

                    if (kj == ki) {
                        Complex lhs = ComplexFromBlock(res.Gg, res.Ijg, kl);
                        Complex rhs = ComplexFromBlock(res.Gg, res.Ijg, ku);
                        Complex di =  ComplexFromBlock(res.Ddi,res.Idi, kj);
                        
                        sum_col += lhs * di * rhs;
                        kl++;
                        ku++;
                    } else if (kj < ki) {
                        kl++;
                    } else {
                        ku++;
                    }
                }

                Complex gg  = ComplexFromBlock(res.Gg, res.Ijg, al);
                Complex djj = ComplexFromBlock(res.Ddi, res.Idi, alj);
                Complex lij = (gg - sum_col) / djj;
                WriteComplex(res.Gg, res.Ijg, al, lij);
    
                sum_diag += lij * lij * djj;
            }

            Complex aii = ComplexFromBlock(res.Ddi, res.Idi, ai);
            Complex piv = aii - sum_diag;
            WriteComplex(res.Ddi, res.Idi, ai, piv);
        }
    }
    
    public ILinearOperator GetLDLTPreconditioner()
    {
        var res = new RowColComplexPreconditioner {
            Idi = [..Idi],
            Ddi = [..Ddi],
            Ig  = [..Ig],
            Jg  = [..Jg],
            Ijg = [..Ijg],
            Gg  = [..Gg]
        };
        DecomposeLDLT(res);
        return res;
    }

    public static double[] DoublesFromBin(string filename, int length)
    {
        using var fs = new FileStream(filename, FileMode.Open, FileAccess.Read, FileShare.Read);
        using var br = new BinaryReader(fs);

        long count = fs.Length / sizeof(double);
        if (fs.Length % sizeof(double) != 0)
        {
            throw new InvalidDataException($"Размер файла {filename} ({fs.Length}) не кратен sizeof(double)");
        }
        if (count != length)
        {
            throw new InvalidDataException($"Неожиданный размер {filename}: ожидалось {length}, получено {count}");
        }

        var data = new double[count];
        for (int i = 0; i < count; i++)
        {
            data[i] = br.ReadDouble();
#if DEBUG
            if (double.IsNaN(data[i])) throw new ArgumentException("Invalid txt file. Read NaN for double");
#endif
        }

        return data;
    }

    public static int[] IntsFromBin(string filename, int length)
    {
        using var fs = new FileStream(filename, FileMode.Open, FileAccess.Read, FileShare.Read);
        using var br = new BinaryReader(fs);

        long count = fs.Length / sizeof(int);
        if (fs.Length % sizeof(int) != 0)
        {
            throw new InvalidDataException($"Размер файла {filename} ({fs.Length}) не кратен sizeof(int)");
        }
        if (count != length)
        {
            throw new InvalidDataException($"Неожиданный размер {filename}: ожидалось {length}, получено {count}");
        }

        var data = new int[count];
        for (int i = 0; i < count; i++) {
            data[i] = br.ReadInt32();
        }

        return data;
    }

    public static RowColComplexMatrix FromBinFiles(string dir_path)
    {
        var rd = new StreamReader(dir_path + "/kuslau");
        var kun = int.Parse(rd.ReadLine()!.Trim());

        // var n = kun - 1;

        var idi = IntsFromBin(dir_path + "/idi", kun+1);
        foreach (var i in Range(0, idi.Length)) idi[i]--;

        var di = DoublesFromBin(dir_path + "/di", idi[^1]);
        var ig = IntsFromBin(dir_path + "/ig", kun + 1);
        foreach (var i in Range(0, ig.Length)) ig[i]--;

        var jg = IntsFromBin(dir_path + "/jg", ig[^1]);
        foreach (var i in Range(0, jg.Length)) jg[i]--;

        var ijg = IntsFromBin(dir_path + "/ijg", jg.Length+1);
        foreach (var i in Range(0, ijg.Length)) ijg[i]--;

        var gg = DoublesFromBin(dir_path + "/gg", ijg[^1]);
        
        return new RowColComplexMatrix{
            Idi = idi,
            Ddi = di,
            Ig = ig,
            Jg = jg,
            Ijg = ijg,
            Gg = gg,
        };
    }

    public SparkAlgos.Types.IMatrix GetComputeMatrix()
    {
        return ToRealCsr().GetComputeMatrix(complexBlocks: true);
    }

    public IEnumerable<Real> FlatNonZero()
    {
        throw new NotImplementedException();
    }

    static void MulBlock(ReadOnlySpan<Real> b, int k, ReadOnlySpan<Real> x, Span<Real> y) {
        if (k == 1)
        {
            y[0] += b[0]*x[0];
            y[1] += b[0]*x[1];
        }
        else if (k == 2)
        {
            y[0] += b[0]*x[0]-b[1]*x[1];
            y[1] += b[1]*x[0]+b[0]*x[1];
        }
        else
        {
            throw new ArgumentOutOfRangeException(nameof(k), k, "block width must be 1 or 2");
        }
    }
    
    public unsafe void Mul(ReadOnlySpan<Real> vec, Span<Real> res)
    {
        if (vec.Length != Size) throw new ArgumentException("vec.Length != this.Size");
        if (res.Length != Size) throw new ArgumentException("res.Length != this.Size");

        int blockRows = Idi.Length - 1;
        int workerCount = Math.Min(Environment.ProcessorCount, blockRows);
        if (workerCount == 0) return;

#if HOST_PARALLEL
        EnsureMulPattern(blockRows);
        fixed (Real* pVec = vec)
        fixed (Real* pRes = res)
        {
            nint vecAddress = (nint)pVec;
            nint resAddress = (nint)pRes;
            Parallel.For(0, workerCount, worker =>
            {
                int firstRow = blockRows * worker / workerCount;
                int endRow = blockRows * (worker + 1) / workerCount;
                MulRows(firstRow, endRow, vecAddress, resAddress);
            });
        }
#else
        res.Clear();
        for (int i = 0; i < blockRows; i++)
        {
            int ib = 2 * i;
            int width = Idi[i + 1] - Idi[i];
            MulBlock(Ddi.AsSpan(Idi[i]), width, vec[ib..], res[ib..]);
        }

        for (int i = 0; i < blockRows; i++)
        {
            int ib = 2 * i;
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int jb = 2 * Jg[k];
                int width = Ijg[k + 1] - Ijg[k];
                MulBlock(Gg.AsSpan(Ijg[k]), width, vec[jb..], res[ib..]);
                MulBlock(Gg.AsSpan(Ijg[k]), width, vec[ib..], res[jb..]);
            }
        }
#endif
    }

#if HOST_PARALLEL
    void EnsureMulPattern(int blockRows)
    {
        if (_mulRowOffsets != null) return;

        var counts = new int[blockRows];
        for (int i = 0; i < blockRows; i++)
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int j = Jg[k];
                if ((uint)j >= (uint)blockRows)
                    throw new ArgumentOutOfRangeException(nameof(Jg), $"Column {j} in block row {i} is out of range");
                if (Ijg[k + 1] - Ijg[k] is not (1 or 2))
                    throw new ArgumentOutOfRangeException(nameof(Ijg), $"Block {k} width must be 1 or 2");
                counts[i]++;
                counts[j]++;
            }
        for (int i = 0; i < blockRows; i++)
            if (Idi[i + 1] - Idi[i] is not (1 or 2))
                throw new ArgumentOutOfRangeException(nameof(Idi), $"Diagonal block {i} width must be 1 or 2");

        var offsets = new int[blockRows + 1];
        for (int i = 0; i < blockRows; i++) offsets[i + 1] = offsets[i] + counts[i];
        var columns = new int[offsets[^1]];
        var blocks = new int[offsets[^1]];
        var next = (int[])offsets.Clone();

        for (int i = 0; i < blockRows; i++)
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int j = Jg[k];
                int pos = next[i]++;
                columns[pos] = j;
                blocks[pos] = k;
                pos = next[j]++;
                columns[pos] = i;
                blocks[pos] = k;
            }

        _mulColumns = columns;
        _mulBlocks = blocks;
        _mulRowOffsets = offsets;
    }

    unsafe void MulRows(int firstRow, int endRow, nint vecAddress, nint resAddress)
    {
        Real* pVec = (Real*)vecAddress;
        Real* pRes = (Real*)resAddress;
        var offsets = _mulRowOffsets!;
        var columns = _mulColumns!;
        var blocks = _mulBlocks!;

        for (int i = firstRow; i < endRow; i++)
        {
            int ib = 2 * i;
            pRes[ib] = 0;
            pRes[ib + 1] = 0;
            MulBlock(Ddi.AsSpan(Idi[i]), Idi[i + 1] - Idi[i],
                new ReadOnlySpan<Real>(pVec + ib, 2), new Span<Real>(pRes + ib, 2));

            for (int edge = offsets[i]; edge < offsets[i + 1]; edge++)
            {
                int jb = 2 * columns[edge];
                int block = blocks[edge];
                MulBlock(Gg.AsSpan(Ijg[block]), Ijg[block + 1] - Ijg[block],
                    new ReadOnlySpan<Real>(pVec + jb, 2), new Span<Real>(pRes + ib, 2));
            }
        }
    }
#endif

    // Expand each complex entry p+ic to [[p, -c], [c, p]]. Both
    // symmetric block positions have the same complex value; the resulting
    // scalar real matrix is generally not symmetric.
    public CSRMatrix ToRealCsr()
    {
        int nb = Idi.Length - 1;
        int n = checked(2 * nb);
        var counts = new long[n];
        for (int i = 0; i < nb; i++)
        {
            int width = Idi[i + 1] - Idi[i];
            counts[2 * i] += width;
            counts[2 * i + 1] += width;
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int j = Jg[k];
                width = Ijg[k + 1] - Ijg[k];
                counts[2 * i] += width;
                counts[2 * i + 1] += width;
                counts[2 * j] += width;
                counts[2 * j + 1] += width;
            }
        }

        var ia = new long[n + 1];
        for (int i = 0; i < n; i++) ia[i + 1] = checked(ia[i] + counts[i]);
        int nnz = checked((int)ia[^1]);
        var ja = new long[nnz];
        var elems = new Real[nnz];
        var next = (long[])ia.Clone();

        void AddBlock(int i, int j, Real p, Real c, bool complex)
        {
            int row = 2 * i;
            int col = 2 * j;
            int pos = checked((int)next[row]++);
            ja[pos] = col;
            elems[pos] = p;
            if (complex)
            {
                pos = checked((int)next[row]++);
                ja[pos] = col + 1;
                elems[pos] = -c;
                pos = checked((int)next[row + 1]++);
                ja[pos] = col;
                elems[pos] = c;
            }
            pos = checked((int)next[row + 1]++);
            ja[pos] = col + 1;
            elems[pos] = p;
        }

        for (int i = 0; i < nb; i++)
        {
            int d0 = Idi[i];
            int dw = Idi[i + 1] - d0;
            AddBlock(i, i, Ddi[d0], dw == 2 ? Ddi[d0 + 1] : 0, dw == 2);
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int g0 = Ijg[k];
                int gw = Ijg[k + 1] - g0;
                Real p = Gg[g0];
                Real c = gw == 2 ? Gg[g0 + 1] : 0;
                AddBlock(i, Jg[k], p, c, gw == 2);
                AddBlock(Jg[k], i, p, c, gw == 2);
            }
        }

        for (int i = 0; i < n; i++)
            Array.Sort(ja, elems, checked((int)ia[i]), checked((int)(ia[i + 1] - ia[i])));
        return new CSRMatrix(ia, ja, elems);
    }

    // Построение CSR3 с нулевой индексацией для PARDISO: верхний треугольник,
    // столбцы в каждой строке по возрастанию, диагональ присутствует.
    // Блочный формат хранит нижний треугольник, поэтому при сборке строки
    // (j, i) из блока (i, j) сохраняются те же значения комплексно-симметричной матрицы.
    public (long[] ia, long[] ja, Complex[] a) ToPardisoComplexCsr()
    {
        int nb = Idi.Length - 1;

        var ia = new long[nb + 1];
        for (int i = 0; i < nb; i++) ia[i + 1] = 1;
        for (int i = 0; i < nb; i++)
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
                ia[Jg[k] + 1]++;
        for (int i = 0; i < nb; i++) ia[i + 1] += ia[i];

        var ja = new long[ia[^1]];
        var a = new Complex[ia[^1]];
        var next = new long[nb];
        Array.Copy(ia, next, nb);

        // Диагональ первой, затем внедиагональные столбцы по возрастанию.
        for (int i = 0; i < nb; i++)
        {
            int w = Idi[i + 1] - Idi[i];
            ja[next[i]] = i;
            a[next[i]] = w == 1
                ? new Complex(Ddi[Idi[i]], 0)
                : new Complex(Ddi[Idi[i]], Ddi[Idi[i] + 1]);
            next[i]++;
        }

        for (int i = 0; i < nb; i++)
            for (int k = Ig[i]; k < Ig[i + 1]; k++)
            {
                int j = Jg[k];
                int i0 = Ijg[k];
                int w = Ijg[k + 1] - i0;
                ja[next[j]] = i;
                a[next[j]] = w == 1
                    ? new Complex(Gg[i0], 0)
                    : new Complex(Gg[i0], Gg[i0 + 1]);
                next[j]++;
            }

        return (ia, ja, a);
    }

}
