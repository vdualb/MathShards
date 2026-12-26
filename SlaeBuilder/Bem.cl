// Dense BEM matrix assembly (V and K^) on GPU.
// Port of MathShards/SlaeBuilder/Bem/ElementIntegrals.cs: singular part of the
// single and double layer kernels is split off and integrated analytically,
// the remainder is computed with Gauss quadrature (order 5, 3 nodes) splitting
// the interval at the projection of point y.
// One work-item assembles one (i, j) element pair, i.e. one entry of each
// matrix - no atomic operations needed.
// NOTE: keep this file ASCII-only: NVRTC (CUDA backend) breaks on UTF-8
// multibyte characters and silently drops everything after them.

#if defined(USE_DOUBLE)
    #define real double
    #if !defined(CUDA)
        #pragma OPENCL EXTENSION cl_khr_fp64 : enable
    #endif
#else
    #define real float
#endif

#define PI 3.14159265358979323846264338327950288
#define NEAR_DIST_RATIO 1.5 // |d| < ratio * h => vicinity of the singularity
#define EPS 1e-10

// Gauss order 5 nodes and weights (MathShards/Quadrature/Gauss.cs),
// same traversal order as on CPU
#define GAUSS_P0 -0.7745966692414834
#define GAUSS_P1 0.0
#define GAUSS_P2 0.7745966692414834
#define GAUSS_W0 0.5555555555555556
#define GAUSS_W1 0.8888888888888888
#define GAUSS_W2 0.5555555555555556

// I0(a) = int_0^h ln|s - a| ds
inline real I0(real a, real h)
{
    // antiderivative: u ln|u| - u, where u = s - a; u ln|u| = 0 at u = 0
    real u0 = 0 - a;
    real u1 = h - a;
    real v0 = u0 == 0 ? 0 : u0 * log(fabs(u0)) - u0;
    real v1 = u1 == 0 ? 0 : u1 * log(fabs(u1)) - u1;
    return v1 - v0;
}

// antiderivative for I1: (s-a)^2/2 ln|s-a| - (s-a)^2/4 + a((s-a) ln|s-a| - (s-a))
inline real I1Antiderivative(real s, real a)
{
    real u = s - a;
    real la = u == 0 ? 0 : log(fabs(u));
    return u * u / 2 * la - u * u / 4 + a * (u * la - u);
}

// I1(a) = int_0^h s ln|s - a| ds
inline real I1(real a, real h)
{
    return I1Antiderivative(h, a) - I1Antiderivative(0, a);
}

// antiderivative for ln sqrt((s-a)^2 + d^2)
inline real LogAntiderivative(real s, real a, real d)
{
    real u = s - a;
    return u * log(u*u + d*d) - 2*u + 2*d*atan(u/d);
}

// int_0^h ln sqrt((s-a)^2 + d^2) ds = 1/2 [Q(h) - Q(0)]
inline real AnalyticLog(real a, real d, real h)
{
    return 0.5 * (LogAntiderivative(h, a, d) - LogAntiderivative(0, a, d));
}

// int_0^h d / ((s-a)^2 + d^2) ds = arctan((h-a)/d) + arctan(a/d)
inline real ArctanIntegral(real a, real d, real h)
{
    return atan((h - a) / d) + atan(a / d);
}

// Remainder integrand: kernel (0 - ln sqrt((s-sY)^2+d^2),
// 1 - 1/((s-sY)^2+d^2)) multiplied by phi(s) = phi0 + tanPart*s;
// for the near remainder phi(sY) is subtracted so it vanishes at the peak.
inline real RestIntegrand(
    real s, real sY, real d,
    real phi0, real tanPart, real phiY,
    int kernelId, int subtractPhiY)
{
    real phi = phi0 + tanPart * s;
    if (subtractPhiY != 0)
    {
        phi -= phiY;
    }

    real r2 = (s-sY)*(s-sY) + d*d;
    if (kernelId == 0)
    {
        return log(sqrt(r2)) * phi;
    }

    return phi / r2;
}

// Gauss order 5 quadrature of the remainder over [s0, s1]
inline real Gauss5Rest(
    real s0, real s1, real sY, real d,
    real phi0, real tanPart, real phiY,
    int kernelId, int subtractPhiY)
{
    real h = s1 - s0;
    real sum = 0;

    real s = s0 + h * (GAUSS_P0 + 1) / 2;
    sum += RestIntegrand(s, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY) * GAUSS_W0;
    s = s0 + h * (GAUSS_P1 + 1) / 2;
    sum += RestIntegrand(s, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY) * GAUSS_W1;
    s = s0 + h * (GAUSS_P2 + 1) / 2;
    sum += RestIntegrand(s, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY) * GAUSS_W2;

    return sum * h / 2;
}

// Quadrature over [0, h] split at the projection of point y:
// the peak lands inside one of the subintervals
inline real QuadRest(
    real sY, real d, real h,
    real phi0, real tanPart, real phiY,
    int kernelId, int subtractPhiY)
{
    real sum = 0;
    if (sY > 0 && sY < h)
    {
        sum += Gauss5Rest(0, sY, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY);
        sum += Gauss5Rest(sY, h, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY);
    }
    else
    {
        sum += Gauss5Rest(0, h, sY, d, phi0, tanPart, phiY, kernelId, subtractPhiY);
    }

    return sum;
}

// int U*(x(s), y) phi(s) ds over the element (single layer potential)
inline real SingleLayerCore(real sY, real d, real h, real phi0, real phi1)
{
    real tanPart = (phi1 - phi0) / h;
    if (fabs(d) < EPS * h)
    {
        // the whole kernel is the logarithmic singularity, integral is analytic
        return -1 / (2 * PI) * (phi0 * I0(sY, h) + tanPart * I1(sY, h));
    }

    if (fabs(d) < NEAR_DIST_RATIO * h)
    {
        // k_sing = -(1/2pi) ln sqrt((s-sY)^2 + d^2) * phi(sY), analytic;
        // remainder is smooth but peak-shaped
        real a0 = AnalyticLog(sY, d, h);
        real phiY = phi0 + tanPart * sY;
        real sing = -1 / (2 * PI) * a0 * phiY;
        real rest = -1 / (2 * PI) * QuadRest(sY, d, h, phi0, tanPart, phiY, 0, 1);
        return sing + rest;
    }

    return -1 / (2 * PI) * QuadRest(sY, d, h, phi0, tanPart, 0, 0, 0);
}

// int gamma_1 U*(x(s), y) phi(s) ds over the element (double layer potential).
// Kernel d/((s-a)^2+d^2) tends to pi*delta(s-a) as d -> 0: integral ->
// phi(sY)/2 (double layer jump). But if y lies exactly on the element line
// (d = 0), the kernel is identically zero - the jump is accounted separately
// by the 1/2 M term of the hat K matrix.
inline real DoubleLayerCore(real sY, real d, real h, real phi0, real phi1)
{
    real tanPart = (phi1 - phi0) / h;
    if (fabs(d) < EPS * h)
    {
        return 0; // y on the element line: kernel n_x . (y - x) / |y - x|^2 = 0
    }

    if (fabs(d) < NEAR_DIST_RATIO * h)
    {
        // k_sing = phi(sY) * d/((s-sY)^2 + d^2): analytic integral (arctan),
        // gives pi * phi(sY) as d -> 0 - the delta-limit
        real phiY = phi0 + tanPart * sY;
        real sing = 1 / (2 * PI) * ArctanIntegral(sY, d, h) * phiY;
        // remainder: d * (phi(s) - phi(sY)) / ((s-sY)^2 + d^2), peak height 1/2
        real rest = 1 / (2 * PI) * d * QuadRest(sY, d, h, phi0, tanPart, phiY, 1, 1);
        return sing + rest;
    }

    return 1 / (2 * PI) * d * QuadRest(sY, d, h, phi0, tanPart, 0, 1, 0);
}

// Projection of point y onto element e (local coordinate sY and distance d
// to the element line) and the double layer integral over it
inline real DoubleLayerOnElement(
    __global const real *nodes,   // 2n, interleaved x, y
    __global const real *tau,     // 2n
    __global const real *normals, // 2n
    __global const real *lengths, // n
    int e, real yx, real yy, real phi0, real phi1)
{
    real rx = yx - nodes[2 * e];
    real ry = yy - nodes[2 * e + 1];
    real sY = rx * tau[2 * e] + ry * tau[2 * e + 1];
    real d = rx * normals[2 * e] + ry * normals[2 * e + 1];
    return DoubleLayerCore(sY, d, lengths[e], phi0, phi1);
}

// Same for the single layer potential, phi = 1 on its own element
inline real SingleLayerOnElement(
    __global const real *nodes,
    __global const real *tau,
    __global const real *normals,
    __global const real *lengths,
    int e, real yx, real yy)
{
    real rx = yx - nodes[2 * e];
    real ry = yy - nodes[2 * e + 1];
    real sY = rx * tau[2 * e] + ry * tau[2 * e + 1];
    real d = rx * normals[2 * e] + ry * normals[2 * e + 1];
    return SingleLayerCore(sY, d, lengths[e], 1, 1);
}

// One work-item assembles V_ij and KHat_ij = K_ij + 1/2 M_ij:
// V_ij = int_{Gamma_i} (V phi_j)(y) dGamma (phi_j - constant on element j),
// K_ij = int_{Gamma_i} (K psi_j)(y) dGamma (psi_j - hat function at node j),
// M_ij = int_{Gamma_i} psi_j(y) dGamma.
__kernel void AssembleVK(
    __global const real *nodes,
    __global const real *tau,
    __global const real *normals,
    __global const real *lengths,
    __global real *v,    // n*n row-major
    __global real *kHat, // n*n row-major
    const int n)
{
    size_t gid = get_global_id(0);
    if (gid >= (size_t)n * (size_t)n)
    {
        return;
    }

    int i = gid / n;
    int j = gid % n;
    int prevJ = (j - 1 + n) % n;
    int nextI = (i + 1) % n;
    real hI = lengths[i];

    real vSum = 0;
    real kSum = 0;

    // Gauss quadrature over test element i (outer integral);
    // hat function psi_j lives on elements j and j-1:
    // on element j (node j is its start): (1, 0),
    // on element j-1 (node j is its end): (0, 1)
    real sY = hI * (GAUSS_P0 + 1) / 2;
    real yx = nodes[2 * i] + sY * tau[2 * i];
    real yy = nodes[2 * i + 1] + sY * tau[2 * i + 1];
    kSum += GAUSS_W0 * (
        DoubleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy, 1, 0) +
        DoubleLayerOnElement(nodes, tau, normals, lengths, prevJ, yx, yy, 0, 1));
    vSum += GAUSS_W0 * SingleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy);

    sY = hI * (GAUSS_P1 + 1) / 2;
    yx = nodes[2 * i] + sY * tau[2 * i];
    yy = nodes[2 * i + 1] + sY * tau[2 * i + 1];
    kSum += GAUSS_W1 * (
        DoubleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy, 1, 0) +
        DoubleLayerOnElement(nodes, tau, normals, lengths, prevJ, yx, yy, 0, 1));
    vSum += GAUSS_W1 * SingleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy);

    sY = hI * (GAUSS_P2 + 1) / 2;
    yx = nodes[2 * i] + sY * tau[2 * i];
    yy = nodes[2 * i + 1] + sY * tau[2 * i + 1];
    kSum += GAUSS_W2 * (
        DoubleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy, 1, 0) +
        DoubleLayerOnElement(nodes, tau, normals, lengths, prevJ, yx, yy, 0, 1));
    vSum += GAUSS_W2 * SingleLayerOnElement(nodes, tau, normals, lengths, j, yx, yy);

    real weight = hI / 2;
    real mIJ = j == i || j == nextI ? hI / 2 : 0;

    v[gid] = vSum * weight;
    kHat[gid] = kSum * weight + 0.5 * mIJ;
}
