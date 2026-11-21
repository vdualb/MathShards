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

namespace MathShards.Matrices.Types;

public interface ILinearOperator {
    void Mul(ReadOnlySpan<Real> vec, Span<Real> res);
}

public interface IMatrix : ILinearOperator
{
    int Size { get; }
    ILinearOperator GetDiPreconditioner();

    SparkAlgos.Types.IMatrix GetComputeMatrix();
    // не нулевый, потому что так проще
    IEnumerable<Real> FlatNonZero();
}

// действия с верхним и нижним треугольниками
public interface IHalves : IMatrix
{
    ReadOnlySpan<Real> Di { get; }
    
    /// нижний треугольник на вектор
    void LMul(ReadOnlySpan<Real> vec, Span<Real> res);
    /// верхний треугольник на вектор
    void UMul(ReadOnlySpan<Real> vec, Span<Real> res);
    
    /// in-place решение L*x=f для x
    void InvLMul(Span<Real> inOut);
    /// in-place решение U*x=f для x
    void InvUMul(Span<Real> inOut);
}

// public interface IPatchable<T>
// {
    
// }
