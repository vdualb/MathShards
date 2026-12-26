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

namespace MathShards.SlaeBuilder.Bem;

using MathShards.TelmaCore;

/// <summary>
/// Граничная сетка: замкнутый контур из n линейных элементов.
/// Узлы нумеруются как элементы: узел i - начало элемента i.
/// Нормаль внешняя: (tau.y, -tau.x)
/// </summary>
public class BoundaryMesh
{
    public PairReal[] Nodes { get; }
    // элемент i соединяет узлы i и (i + 1) % n
    public int ElementCount => Nodes.Length;

    readonly PairReal[] _tau;     // единичный касательный вектор элемента
    readonly Real[] _lengths;     // длины элементов
    readonly PairReal[] _normals; // внешние нормали элементов

    public BoundaryMesh(PairReal[] nodes)
    {
        if (nodes.Length < 3)
        {
            throw new ArgumentException("Замкнутый контур требует минимум 3 узлов");
        }

        Nodes = nodes;
        var n = nodes.Length;
        _tau = new PairReal[n];
        _lengths = new Real[n];
        _normals = new PairReal[n];

        for (int i = 0; i < n; i++)
        {
            var a = nodes[i];
            var b = nodes[(i + 1) % n];
            var d = b - a;
            var len = d.Norm;
            if (len == 0)
            {
                throw new ArgumentException($"Элемент {i} вырожден (нулевая длина)");
            }

            _lengths[i] = len;
            _tau[i] = d / len;
            // контур должен обходиться против часовой стрелки,
            // тогда (tau.y, -tau.x) смотрит наружу
            _normals[i] = new PairReal(_tau[i].Y, -_tau[i].X);
        }

        // удвоенная площадь по формуле площади Гаусса должна быть положительна
        // при обходе против часовой стрелки
        Real area2 = 0;
        for (int i = 0; i < n; i++)
        {
            var a = nodes[i];
            var b = nodes[(i + 1) % n];
            area2 += a.X * b.Y - a.Y * b.X;
        }

        if (area2 < 0)
        {
            throw new ArgumentException("Контур должен обходиться против часовой стрелки");
        }
    }

    public PairReal Tau(int e) => _tau[e];
    public PairReal Normal(int e) => _normals[e];
    public Real Length(int e) => _lengths[e];

    // Массивы геометрии для загрузки на устройство (не копируются)
    public PairReal[] TauAll() => _tau;
    public PairReal[] NormalsAll() => _normals;
    public Real[] Lengths() => _lengths;

    // точка элемента e при локальной координате s из [0, Length(e)]
    public PairReal Point(int e, Real s) => Nodes[e] + s * _tau[e];

    // середина элемента
    public PairReal Center(int e) => Point(e, _lengths[e] / 2);
}
