#include <algorithm>
#include <cmath>
#include "booz_xform.hpp"

using namespace booz_xform;

/** Matrix of the derivative of the trigonometric interpolant on an even
    number n of points in [0, 2 pi).
*/
static Eigen::MatrixXd derivative(int n) {
  Eigen::MatrixXd d = Eigen::MatrixXd::Zero(n, n);
  for (int k = 0; k < n; k++) {
    for (int i = 0; i < n; i++) {
      if (i == k) continue;
      double x = (i - k) * pi / n;
      d(i, k) = (((i - k) % 2 == 0) ? 0.5 : -0.5) * cos(x) / sin(x);
    }
  }
  return d;
}

boozfloat Booz_xform::compute_radial_current_drift(
    const Vector& iotas,
    const Matrix& rmnc0, const Matrix& rmns0,
    const Matrix& zmnc0, const Matrix& zmns0,
    const Matrix& lmnc0, const Matrix& lmns0) const {
  const int ns = iotas.size();
  // The innermost half-grid surfaces depend on the extrapolation to the axis.
  const int first = 3, max_surfaces = 20;
  if (ns <= first) return 0.0;

  // Enough points for the products of the metric and the field
  const int nu = 4 * xm.maxCoeff() + 8;
  const int nv = 4 * (xn.abs().maxCoeff() / nfp) + 8;
  Matrix c(nu * nv, mnmax), s(nu * nv, mnmax);
  for (int k = 0; k < mnmax; k++) {
    for (int iv = 0; iv < nv; iv++) {
      for (int iu = 0; iu < nu; iu++) {
        double angle = 2 * pi * (xm[k] * iu / (double)nu - xn[k] / nfp * iv / (double)nv);
        c(iu + nu * iv, k) = cos(angle);
        s(iu + nu * iv, k) = sin(angle);
      }
    }
  }
  const Eigen::VectorXd m = xm.cast<double>(), n = xn.cast<double>();
  const Eigen::MatrixXd du = derivative(nu), dv = nfp * derivative(nv).transpose();
  auto d_u = [&](const Vector& f) -> Vector {
    Eigen::MatrixXd g = du * Eigen::Map<const Eigen::MatrixXd>(f.data(), nu, nv);
    return Eigen::Map<Eigen::ArrayXd>(g.data(), nu * nv);
  };
  auto d_v = [&](const Vector& f) -> Vector {
    Eigen::MatrixXd g = Eigen::Map<const Eigen::MatrixXd>(f.data(), nu, nv) * dv;
    return Eigen::Map<Eigen::ArrayXd>(g.data(), nu * nv);
  };
  // Value and derivatives of sum a cos(m u - n v) + b sin(m u - n v)
  auto value = [&](const Vector& a, const Vector& b) -> Vector {
    return (c.matrix() * a.matrix() + s.matrix() * b.matrix()).array();
  };
  auto slope = [&](const Vector& a, const Vector& b, const Eigen::VectorXd& k) -> Vector {
    return (c.matrix() * b.matrix().cwiseProduct(k)
            - s.matrix() * a.matrix().cwiseProduct(k)).array();
  };

  const Vector zero = Vector::Zero(mnmax);
  const double hs = 1.0 / (ns - 1.0);
  double current = 0, grad_b = 0;
  const int surfaces = std::min(max_surfaces, ns - first);
  for (int i = 0; i < surfaces; i++) {
    const int j = (surfaces == 1) ? first
      : first + (int)std::lround(i * (ns - 1.0 - first) / (surfaces - 1));
    const double s_half = hs * (j - 0.5);
    // Amplitudes on the half grid and their radial derivatives. Those with odd
    // m vary as sqrt(s).
    auto half = [&](const Matrix& x, Vector& mean, Vector& ds) {
      mean = zero;
      ds = zero;
      if (x.size() == 0) return;
      for (int k = 0; k < mnmax; k++) {
        const bool odd = xm[k] % 2 != 0;
        const double outer = x(k, j) / (odd ? sqrt(hs * j) : 1.0);
        const double inner = x(k, j - 1) / (odd ? sqrt(hs * (j - 1)) : 1.0);
        const double root = odd ? sqrt(s_half) : 1.0;
        mean[k] = 0.5 * (outer + inner) * root;
        ds[k] = (outer - inner) / hs * root + (odd ? 0.5 * mean[k] / s_half : 0.0);
      }
    };
    Vector rc, rs, zc, zs, rc_s, rs_s, zc_s, zs_s;
    half(rmnc0, rc, rc_s);
    half(rmns0, rs, rs_s);
    half(zmnc0, zc, zc_s);
    half(zmns0, zs, zs_s);
    const Vector ls = lmns0.col(j);
    const Vector lc = asym ? Vector(lmnc0.col(j)) : zero;

    const Vector r = value(rc, rs), r_s = value(rc_s, rs_s), z_s = value(zc_s, zs_s);
    const Vector r_u = slope(rc, rs, m), r_v = slope(rc, rs, -n);
    const Vector z_u = slope(zc, zs, m), z_v = slope(zc, zs, -n);
    const Vector jacobian = r * (r_u * z_s - r_s * z_u);
    // The derivative of the toroidal flux does not depend on the surface and
    // cancels in the ratio.
    const Vector bsupu = (iotas[j] - slope(lc, ls, -n)) / jacobian;
    const Vector bsupv = (1.0 + slope(lc, ls, m)) / jacobian;
    const Vector g_uv = r_u * r_v + z_u * z_v;
    const Vector bsubu = (r_u.square() + z_u.square()) * bsupu + g_uv * bsupv;
    const Vector bsubv = g_uv * bsupu + (r.square() + r_v.square() + z_v.square()) * bsupv;
    const Vector b_squared = bsupu * bsubu + bsupv * bsubv;
    const Vector log_b = 0.5 * b_squared.log();
    // (drift / (sqrt(g) B))^2 times the volume element sqrt(g)
    const Vector weight = 1.0 / (b_squared * jacobian.abs());
    current += (weight * (d_u(bsubv) - d_v(bsubu)).square()).mean();
    grad_b += (weight * (bsubu * d_v(log_b) - bsubv * d_u(log_b)).square()).mean();
  }
  return sqrt(current / grad_b);
}
