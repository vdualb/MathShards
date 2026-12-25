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

using static MathShards.Quadrature.Gauss;

// Интегралы ядер простого и двойного слоя по прямому элементу.
// Cингулярная часть выделяется и интегрируется аналитически,
// остаток - численно квадратурой Гаусса.
public static class ElementIntegrals
{
    const Real NEAR_DIST_RATIO = 1.5; // окрестность особенности
    const Real EPS = 1e-10;

    
    /// Интеграл U*(x(s), y) phi(s) ds по элементу (потенциал простого слоя).
    /// phi задана через значения в узлах phi0 = phi(0), phi1 = phi(h).
    public static Real SingleLayer(Real sY, Real d, Real h, Real phi0, Real phi1)
    {
        var tanPart = (phi1 - phi0) / h;
        if (Math.Abs(d) < EPS * h)
        {
            // всё ядро - логарифмическая особенность, интеграл аналитический
            return -1 / (2 * Math.PI) * (phi0 * I0(sY, h) + tanPart * I1(sY, h));
        }

        if (Math.Abs(d) < NEAR_DIST_RATIO * h)
        {
            // k_sing = -(1/2pi) ln sqrt((s-sY)^2 + d^2) * phi(sY), аналитически;
            // остаток гладкий, но пикообразный
            var a0 = AnalyticLog(sY, d, h);
            var phiY = phi0 + tanPart * sY;
            var sing = -1 / (2 * Math.PI) * a0 * phiY;
            var rest = -1 / (2 * Math.PI) * QuadNear(
                s => Math.Log(Math.Sqrt((s - sY) * (s - sY) + d * d)) * (phi0 + tanPart * s - phiY),
                sY, d, h
            );
            return sing + rest;
        }

        return -1 / (2 * Math.PI) * QuadNear(s =>
            Math.Log(Math.Sqrt((s - sY) * (s - sY) + d * d)) * (phi0 + tanPart * s), sY, d, h);
    }

    /// Интеграл gamma_1 U*(x, y) phi(s) ds по элементу (потенциал двойного слоя).
    /// Ядро d/((s-a)^2+d^2) при d -> 0 стремится к pi*delta(s-a):
    /// интеграл -> phi(sY)/2 (скачок двойного слоя). Но если y лежит на линии
    /// элемента (d = 0 точно), ядро тождественно ноль - скачок учитывается
    /// отдельно слагаемым 1/2 M в матрице hat K.
    public static Real DoubleLayer(Real sY, Real d, Real h, Real phi0, Real phi1)
    {
        var tanPart = (phi1 - phi0) / h;
        if (Math.Abs(d) < EPS * h)
        {
            return 0; // y на линии элемента: ядро n_x . (y - x) / |y - x|^2 = 0
        }

        if (Math.Abs(d) < NEAR_DIST_RATIO * h)
        {
            // k_sing = phi(sY) * d/((s-sY)^2 + d^2): интеграл аналитический (arctan),
            // при d -> 0 даёт pi * phi(sY) - дельта-предел, скачок двойного слоя
            var phiY = phi0 + tanPart * sY;
            var sing = 1 / (2 * Math.PI) * ArctanIntegral(sY, d, h) * phiY;
            // остаток: d * (phi(s) - phi(sY)) / ((s-sY)^2 + d^2), пик высоты 1/2
            var rest = 1 / (2 * Math.PI) * d * QuadNear(
                s => (phi0 + tanPart * s - phiY) / ((s - sY) * (s - sY) + d * d),
                sY, d, h
            );
            return sing + rest;
        }

        return 1 / (2 * Math.PI) * d * QuadNear(
            s => (phi0 + tanPart * s) / ((s - sY) * (s - sY) + d * d),
            sY, d, h
        );
    }

    /// I0(a) = int_0^h ln|s - a| ds
    public static Real I0(Real a, Real h)
    {
        // первообразная: u ln|u| - u, где u = s - a; u ln|u| = 0 при u = 0
        static Real U(Real u) => u == 0 ? 0 : u * Math.Log(Math.Abs(u)) - u;
        return U(h - a) - U(0 - a);
    }

    /// I1(a) = int_0^h s ln|s - a| ds
    public static Real I1(Real a, Real h)
    {
        // первообразная: (s-a)^2/2 ln|s-a| - (s-a)^2/4 + a((s-a) ln|s-a| - (s-a))
        static Real P(Real s, Real a)
        {
            var u = s - a;
            return u * u / 2 * LogAbs(u) - u * u / 4 + a * (u * LogAbs(u) - u);
        }

        return P(h, a) - P(0, a);
    }

    // int_0^h ln sqrt((s-a)^2 + d^2) ds = 1/2 [Q(h) - Q(0)]
    static Real AnalyticLog(Real a, Real d, Real h)
    {
        static Real Q(Real s, Real a, Real d)
        {
            var u = s - a;
            return u * Math.Log(u * u + d * d) - 2 * u + 2 * d * Math.Atan(u / d);
        }

        return 0.5 * (Q(h, a, d) - Q(0, a, d));
    }

    // int_0^h d / ((s-a)^2 + d^2) ds = arctan((h-a)/d) + arctan(a/d)
    static Real ArctanIntegral(Real a, Real d, Real h)
    {
        return Math.Atan((h - a) / d) + Math.Atan(a / d);
    }

    static Real LogAbs(Real u) => u == 0 ? 0 : Math.Log(Math.Abs(u));

    // квадратура Гаусса по [0, h] с разбиением в проекции точки y (для гладких, но пикообразных)
    static Real QuadNear(Func<Real, Real> f, Real sY, Real d, Real h)
    {
        var quad = Get1DOrder5();
        Real sum = 0;

        // разбиваем в точке проекции: пик попадает внутрь одного отрезка
        if (sY > 0 && sY < h)
        {
            sum += Integrate1DOrder5(0, sY, f);
            sum += Integrate1DOrder5(sY, h, f);
        }
        else
        {
            sum += Integrate1DOrder5(0, h, f);
        }

        return sum;
    }
}
