#include "../include/wall_streams.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace combaero {
namespace {

struct Matrix {
  std::size_t rows = 0;
  std::size_t cols = 0;
  std::vector<double> v;

  Matrix() = default;
  Matrix(std::size_t r, std::size_t c) : rows(r), cols(c), v(r * c, 0.0) {}
  double &operator()(std::size_t i, std::size_t j) { return v[i * cols + j]; }
  double operator()(std::size_t i, std::size_t j) const { return v[i * cols + j]; }
};

// C(:, c0..) += A(:, a0 .. a0 + B.rows) B(:, b0..b1)
void add_product(Matrix &C, std::size_t c0, const Matrix &A, std::size_t a0, const Matrix &B,
                 std::size_t b0, std::size_t b1) {
  for (std::size_t i = 0; i < A.rows; ++i) {
    for (std::size_t k = 0; k < B.rows; ++k) {
      const double f = A(i, a0 + k);
      if (f == 0.0) {
        continue;
      }
      for (std::size_t j = b0; j < b1; ++j) {
        C(i, c0 + j - b0) += f * B(k, j);
      }
    }
  }
}

// C(:, c0..) += f A(:, a0..a1)
void add_columns(Matrix &C, std::size_t c0, const Matrix &A, std::size_t a0, std::size_t a1,
                 double f = 1.0) {
  for (std::size_t i = 0; i < A.rows; ++i) {
    for (std::size_t j = a0; j < a1; ++j) {
      C(i, c0 + j - a0) += f * A(i, j);
    }
  }
}

// Solves (I - P) x = b for P >= 0 given what its rows lack of 1, star to mesh:
// no subtraction, so a stream next to rest keeps its small part beside large
// ones.
struct Mesh {
  Matrix g;
  std::vector<double> total;

  Mesh(Matrix P, std::vector<double> lack) : g(std::move(P)), total(lack.size()) {
    const std::size_t n = total.size();
    for (std::size_t k = 0; k < n; ++k) {
      total[k] = lack[k];
      for (std::size_t j = k + 1; j < n; ++j) {
        total[k] += g(k, j);
      }
      for (std::size_t i = k + 1; i < n; ++i) {
        const double f = g(i, k) / total[k];
        lack[i] += f * lack[k];
        for (std::size_t j = k + 1; j < n; ++j) {
          g(i, j) += j == i ? 0.0 : f * g(k, j);
        }
        g(i, k) = f;
      }
    }
  }

  void solve(Matrix &x) const {
    const std::size_t n = total.size();
    for (std::size_t k = 0; k < n; ++k) {
      for (std::size_t i = k + 1; i < n; ++i) {
        for (std::size_t c = 0; c < x.cols; ++c) {
          x(i, c) += g(i, k) * x(k, c);
        }
      }
    }
    for (std::size_t k = n; k-- > 0;) {
      for (std::size_t c = 0; c < x.cols; ++c) {
        for (std::size_t j = k + 1; j < n; ++j) {
          x(k, c) += g(k, j) * x(j, c);
        }
        x(k, c) /= total[k];
      }
    }
  }
};

// A slice of the walls. Columns: the rises that enter it with the nf forward
// streams and with the ng backward ones, then the sources. Rows: the rises that
// leave it forward (A) and backward (B), and all streams' means in it (M).
struct Slice {
  Matrix A, B, M;
};

struct Exponential {
  Matrix whole, mean;  // at the slice's far end, and the mean over the slice
};

// y' = H y + S over a slice, S the columns of H from n on: of y by its value at
// the slice's start and by S. ``dH`` and ``of``: instead its change by dH.
Exponential exponential(const Matrix &H, const Matrix *dH = nullptr) {
  const std::size_t n = H.rows;
  Exponential e{Matrix(n, H.cols), Matrix(n, H.cols)};
  Matrix power(n, H.cols);  // H^q / q!, sources with it
  Matrix dpower(n, H.cols);
  for (std::size_t i = 0; i < n; ++i) {
    power(i, i) = 1.0;
  }
  if (dH == nullptr) {
    add_columns(e.whole, 0, power, 0, H.cols);
    add_columns(e.mean, 0, power, 0, H.cols);
  }
  for (int q = 1; q <= kStreamSliceTerms; ++q) {
    // H^q = H H^(q-1), on the sources H^(q-1) S
    Matrix next(n, H.cols);
    Matrix dnext(n, H.cols);
    if (q == 1) {
      next = H;
      if (dH != nullptr) {
        dnext = *dH;
      }
    } else {
      add_product(next, 0, H, 0, power, 0, H.cols);
      if (dH != nullptr) {
        add_product(dnext, 0, H, 0, dpower, 0, H.cols);
        add_product(dnext, 0, *dH, 0, power, 0, H.cols);
      }
    }
    for (std::size_t i = 0; i < next.v.size(); ++i) {
      next.v[i] /= q;
      dnext.v[i] /= q;
    }
    power = std::move(next);
    dpower = std::move(dnext);
    const Matrix &term = dH == nullptr ? power : dpower;
    add_columns(e.whole, 0, term, 0, H.cols);
    add_columns(e.mean, 0, term, 0, H.cols, 1.0 / (q + 1.0));
  }
  return e;
}

// Inverse of a small matrix near 1.
Matrix inverse(Matrix a) {
  const std::size_t n = a.rows;
  Matrix b(n, n);
  for (std::size_t i = 0; i < n; ++i) {
    b(i, i) = 1.0;
  }
  for (std::size_t k = 0; k < n; ++k) {
    const double p = 1.0 / a(k, k);
    for (std::size_t j = 0; j < n; ++j) {
      a(k, j) *= p;
      b(k, j) *= p;
    }
    for (std::size_t i = 0; i < n; ++i) {
      const double f = a(i, k);
      if (i == k || f == 0.0) {
        continue;
      }
      for (std::size_t j = 0; j < n; ++j) {
        a(i, j) -= f * a(k, j);
        b(i, j) -= f * b(k, j);
      }
    }
  }
  return b;
}

// u = z / (1 - e^-z) and its slope, z >= 0: a wall's inlet difference over its
// mean where it falls as e^(-z x).
std::pair<double, double> inlet_over_mean(double z) {
  if (z < 1e-3) {
    const double z2 = z * z;
    return {1.0 + z / 2.0 + z2 / 12.0 - z2 * z2 / 720.0, 0.5 + z / 6.0 - z * z2 / 180.0};
  }
  const double e = std::exp(-z);
  const double f = -std::expm1(-z);
  return {z / f, (f - z * e) / (f * f)};
}

// psi = 1 / (1 - e^-z) - 1 / z and its slope, z >= 0: the mean of a rise over the
// whole of it where the difference that drives it falls as e^(-z x).
std::pair<double, double> mean_over_rise(double z) {
  if (z < 1e-2) {
    const double z2 = z * z;
    return {0.5 + z / 12.0 - z * z2 / 720.0, 1.0 / 12.0 - z2 / 240.0 + z2 * z2 / 6048.0};
  }
  const double f = -std::expm1(-z);
  return {1.0 / f - 1.0 / z, 1.0 / (z * z) - std::exp(-z) / (f * f)};
}

// One wall that shares no stream: epsilon-NTU, exact at any size, where the
// rounding of the doubled slices would grow with it.
struct Lone {
  double drive = 0.0;
  double by_dT = 0.0;
  double by_rate_a = 0.0;
  double by_rate_b = 0.0;
  // Each side's mean rise over its whole one, and that one's slopes by the rates.
  struct Part {
    double v, by_rate_a, by_rate_b;
  };
  Part part_a, part_b;
};

Lone lone_wall(const StreamWall &w) {
  // In counterflow the difference falls towards the outlet of the stream that
  // changes more, beside which the other enters with its whole rise: D = (dT - r
  // D) / u, r the lesser rate.
  const bool b_more = w.rate_b > w.rate_a;
  const double most = b_more ? w.rate_b : w.rate_a;
  const double less = b_more ? w.rate_a : w.rate_b;
  const auto [u, slope] = inlet_over_mean(w.counterflow ? most - less : most + less);
  Lone r;
  r.by_dT = 1.0 / (u + (w.counterflow ? less : 0.0));
  r.drive = w.dT * r.by_dT;
  const double by_most = -r.drive * r.by_dT * slope;
  const double by_less = w.counterflow ? -r.drive * r.by_dT * (1.0 - slope) : by_most;
  r.by_rate_a = b_more ? by_less : by_most;
  r.by_rate_b = b_more ? by_most : by_less;
  const auto [psi, dpsi] = mean_over_rise(w.counterflow ? most - less : most + less);
  const double by_z_less = w.counterflow ? -dpsi : dpsi;
  const Lone::Part of_most{psi, b_more ? by_z_less : dpsi, b_more ? dpsi : by_z_less};
  const Lone::Part of_less = w.counterflow
                                 ? Lone::Part{1.0 - psi, -of_most.by_rate_a, -of_most.by_rate_b}
                                 : of_most;
  r.part_a = b_more ? of_less : of_most;
  r.part_b = b_more ? of_most : of_less;
  return r;
}

// Streams that walls join, one to nf forward, then the backward ones.
class Doubling {
 public:
  // H: rows s dtheta/dx of all streams; columns the streams' rises, then the
  // sources: each wall's dT, all fixed temperatures by 1 K, and the walls' dT
  // as they are. dH: by each rate, without the sources but the last.
  Doubling(Matrix H, std::vector<Matrix> dH, std::size_t forward)
      : nf_(forward), n_(H.rows), ng_(H.rows - forward), cols_(H.cols) {
    double most = 0.0;
    for (std::size_t i = 0; i < n_; ++i) {
      double row = 0.0;
      for (std::size_t j = 0; j < n_; ++j) {
        row += std::abs(H(i, j));
      }
      most = std::max(most, row);
    }
    while (std::ldexp(most, -steps_) > std::ldexp(1.0, -kStreamSliceBits)) {
      ++steps_;
    }
    const double h = std::ldexp(1.0, -steps_);
    for (double &x : H.v) {
      x *= h;
    }
    for (Matrix &d : dH) {
      for (double &x : d.v) {
        x *= h;
      }
    }
    first_slice(H, dH);
    for (int k = 0; k < steps_; ++k) {
      double_up();
    }
  }

  const Slice &whole() const { return s_; }
  const std::vector<Slice> &slopes() const { return d_; }

 private:
  std::size_t nf_, n_, ng_, cols_;
  int steps_ = 0;
  Slice s_;
  std::vector<Slice> d_;

  // From the values at the slice's start to what enters it: its backward streams
  // enter at the far end.
  void first_slice(const Matrix &H, const std::vector<Matrix> &dH) {
    const Exponential e = exponential(H);
    Matrix vv(ng_, ng_);
    for (std::size_t i = 0; i < ng_; ++i) {
      for (std::size_t j = 0; j < ng_; ++j) {
        vv(i, j) = e.whole(nf_ + i, nf_ + j);
      }
    }
    const Matrix T = inverse(vv);
    // v0 = T (v_h - E_vu u0 - source)
    Matrix turned(ng_, cols_);  // E's rows of the backward streams without E_vv
    for (std::size_t i = 0; i < ng_; ++i) {
      for (std::size_t j = 0; j < cols_; ++j) {
        turned(i, j) = j < nf_ || j >= n_ ? -e.whole(nf_ + i, j) : 0.0;
      }
      turned(i, nf_ + i) = 1.0;
    }
    s_.B = Matrix(ng_, cols_);
    add_product(s_.B, 0, T, 0, turned, 0, cols_);
    const auto through = [&](const Matrix &y, std::size_t first, std::size_t rows) {
      Matrix out(rows, cols_);
      for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols_; ++j) {
          out(i, j) = j < nf_ || j >= n_ ? y(first + i, j) : 0.0;
          for (std::size_t k = 0; k < ng_; ++k) {
            out(i, j) += y(first + i, nf_ + k) * s_.B(k, j);
          }
        }
      }
      return out;
    };
    s_.A = through(e.whole, 0, nf_);
    s_.M = through(e.mean, 0, n_);
    const std::size_t c = n_ + 1;
    for (const Matrix &d : dH) {
      Matrix reduced(n_, c);  // H with the walls' dT as they are for its sources
      for (std::size_t i = 0; i < n_; ++i) {
        for (std::size_t j = 0; j < c; ++j) {
          reduced(i, j) = H(i, j < n_ ? j : cols_ - 1);
        }
      }
      const Exponential g = exponential(reduced, &d);
      const auto at = [&](const Matrix &m, std::size_t i, std::size_t j) {
        return m(i, j < n_ ? j : cols_ - 1);
      };
      Slice t{Matrix(nf_, c), Matrix(ng_, c), Matrix(n_, c)};
      // dv0 = -T (dE_vu u0 + dE_vv v0 + d source)
      Matrix moved(ng_, c);
      const auto change = [&](const Matrix &dy, std::size_t row, std::size_t j) {
        double x = j < nf_ || j >= n_ ? dy(row, j) : 0.0;
        for (std::size_t k = 0; k < ng_; ++k) {
          x += dy(row, nf_ + k) * at(s_.B, k, j);
        }
        return x;
      };
      for (std::size_t i = 0; i < ng_; ++i) {
        for (std::size_t j = 0; j < c; ++j) {
          moved(i, j) = -change(g.whole, nf_ + i, j);
        }
      }
      add_product(t.B, 0, T, 0, moved, 0, c);
      for (std::size_t j = 0; j < c; ++j) {
        for (std::size_t i = 0; i < n_; ++i) {
          t.M(i, j) = change(g.mean, i, j);
          for (std::size_t k = 0; k < ng_; ++k) {
            t.M(i, j) += e.mean(i, nf_ + k) * t.B(k, j);
          }
        }
        for (std::size_t i = 0; i < nf_; ++i) {
          t.A(i, j) = change(g.whole, i, j);
          for (std::size_t k = 0; k < ng_; ++k) {
            t.A(i, j) += e.whole(i, nf_ + k) * t.B(k, j);
          }
        }
      }
      d_.push_back(std::move(t));
    }
  }

  // The slice joined to itself: u and v at the joint, then what leaves.
  void double_up() {
    const Matrix &A = s_.A;
    const Matrix &B = s_.B;
    const Matrix &M = s_.M;
    const std::size_t loss = cols_ - 2;
    // 1 less the row sums of R1 R2: what leaves the joint for good.
    std::vector<double> back(ng_, 0.0);
    std::vector<double> lack(nf_, 0.0);
    for (std::size_t i = 0; i < ng_; ++i) {
      back[i] = B(i, loss);
      for (std::size_t j = nf_; j < n_; ++j) {
        back[i] += B(i, j);
      }
    }
    for (std::size_t i = 0; i < nf_; ++i) {
      lack[i] = A(i, loss);
      for (std::size_t j = 0; j < nf_; ++j) {
        lack[i] += A(i, j);
      }
      for (std::size_t j = 0; j < ng_; ++j) {
        lack[i] += A(i, nf_ + j) * back[j];
      }
    }
    Matrix P(nf_, nf_);
    add_product(P, 0, A, nf_, B, 0, nf_);
    const Mesh mesh(std::move(P), std::move(lack));
    Matrix U(nf_, cols_);
    add_columns(U, 0, A, 0, nf_);
    add_columns(U, n_, A, n_, cols_);
    add_product(U, nf_, A, nf_, B, nf_, cols_);
    mesh.solve(U);
    Matrix V(ng_, cols_);
    add_product(V, 0, B, 0, U, 0, cols_);
    add_columns(V, nf_, B, nf_, cols_);

    for (Slice &t : d_) {
      const std::size_t c = n_ + 1;
      const Matrix Uc = reduced(U);
      const Matrix Vc = reduced(V);
      Matrix X(ng_, c);
      add_product(X, 0, t.B, 0, Uc, 0, c);
      add_columns(X, nf_, t.B, nf_, c);
      Matrix dU(nf_, c);
      add_columns(dU, 0, t.A, 0, nf_);
      add_columns(dU, n_, t.A, n_, c);
      add_product(dU, 0, t.A, nf_, Vc, 0, c);
      add_product(dU, 0, A, nf_, X, 0, c);
      mesh.solve(dU);
      Matrix dV = std::move(X);
      add_product(dV, 0, B, 0, dU, 0, c);

      Slice next{Matrix(nf_, c), Matrix(ng_, c), Matrix(n_, c)};
      add_product(next.A, 0, t.A, 0, Uc, 0, c);
      add_product(next.A, 0, A, 0, dU, 0, c);
      add_columns(next.A, nf_, t.A, nf_, c);
      add_product(next.B, 0, t.B, nf_, Vc, 0, c);
      add_product(next.B, 0, B, nf_, dV, 0, c);
      add_columns(next.B, 0, t.B, 0, nf_);
      add_columns(next.B, n_, t.B, n_, c);
      add_product(next.M, 0, t.M, 0, Uc, 0, c);
      add_product(next.M, 0, M, 0, dU, 0, c);
      add_product(next.M, 0, t.M, nf_, Vc, 0, c);
      add_product(next.M, 0, M, nf_, dV, 0, c);
      add_columns(next.M, 0, t.M, 0, n_);
      add_columns(next.M, n_, t.M, n_, c, 2.0);
      for (double &x : next.M.v) {
        x *= 0.5;
      }
      t = std::move(next);
    }

    Slice next{Matrix(nf_, cols_), Matrix(ng_, cols_), Matrix(n_, cols_)};
    add_product(next.A, 0, A, 0, U, 0, cols_);
    add_columns(next.A, nf_, A, nf_, cols_);
    add_product(next.B, 0, B, nf_, V, 0, cols_);
    add_columns(next.B, 0, B, 0, nf_);
    add_columns(next.B, n_, B, n_, cols_);
    add_product(next.M, 0, M, 0, U, 0, cols_);
    add_product(next.M, 0, M, nf_, V, 0, cols_);
    add_columns(next.M, 0, M, 0, n_);
    add_columns(next.M, n_, M, n_, cols_, 2.0);
    for (double &x : next.M.v) {
      x *= 0.5;
    }
    s_ = std::move(next);
    passed_from_lost();
  }

  // What a slice lets through of a stream is 1 less what the others and the
  // fixed temperatures take of it. Kept as a number near 1 its rounding would
  // double with every step: 3e-7 of a wall's heat beside gas at rest.
  void passed_from_lost() {
    for (Matrix *m : {&s_.A, &s_.B}) {
      for (std::size_t i = 0; i < m->rows; ++i) {
        const std::size_t own = m == &s_.A ? i : nf_ + i;
        double taken = (*m)(i, cols_ - 2);
        for (std::size_t j = 0; j < n_; ++j) {
          taken += j == own ? 0.0 : (*m)(i, j);
        }
        if (taken < 0.5) {
          (*m)(i, own) = 1.0 - taken;
        }
      }
    }
  }

  Matrix reduced(const Matrix &m) const {
    Matrix r(m.rows, n_ + 1);
    for (std::size_t i = 0; i < m.rows; ++i) {
      for (std::size_t j = 0; j < n_; ++j) {
        r(i, j) = m(i, j);
      }
      r(i, n_) = m(i, cols_ - 1);
    }
    return r;
  }
};

}  // namespace

StreamWallDrives stream_wall_drives(std::size_t streams, const std::vector<StreamWall> &walls,
                                    bool slopes) {
  const std::size_t n = walls.size();
  StreamWallDrives out;
  out.drive.assign(n, 0.0);
  out.rise.assign(streams, 0.0);
  out.mean.assign(streams, 0.0);
  const auto table = [&](std::size_t rows) {
    return std::vector<std::vector<double>>(rows, std::vector<double>(n));
  };
  if (slopes) {
    out.by_dT = table(n);
    out.by_rate_a = table(n);
    out.by_rate_b = table(n);
    out.rise_by_dT = table(streams);
    out.rise_by_rate_a = table(streams);
    out.rise_by_rate_b = table(streams);
    out.mean_by_dT = table(streams);
    out.mean_by_rate_a = table(streams);
    out.mean_by_rate_b = table(streams);
  }

  for (std::size_t j = 0; j < n; ++j) {
    if (walls[j].a < 0 && walls[j].b < 0) {  // between two fixed temperatures
      out.drive[j] = walls[j].dT;
      if (slopes) {
        out.by_dT[j][j] = 1.0;
      }
    }
  }

  // Which way each stream runs along the walls it reaches, and the streams that
  // walls join. Where walls of both arrangements close a ring no one direction
  // fits (``folds``).
  std::vector<int> turn(streams, 0);
  std::vector<std::size_t> group(streams, 0);
  std::vector<bool> folds;
  for (std::size_t first = 0; first < streams; ++first) {
    if (turn[first] != 0) {
      continue;
    }
    const std::size_t g = folds.size();
    folds.push_back(false);
    turn[first] = 1;
    group[first] = g;
    std::vector<std::size_t> open = {first};
    while (!open.empty()) {
      const int i = static_cast<int>(open.back());
      open.pop_back();
      for (const StreamWall &w : walls) {
        if ((w.a != i && w.b != i) || w.a < 0 || w.b < 0) {
          continue;
        }
        const auto j = static_cast<std::size_t>(w.a == i ? w.b : w.a);
        const int way = turn[static_cast<std::size_t>(i)] * (w.counterflow ? -1 : 1);
        if (turn[j] == 0) {
          turn[j] = way;
          group[j] = g;
          open.push_back(j);
        } else if (turn[j] != way) {
          folds[g] = true;
        }
      }
    }
  }

  for (std::size_t g = 0; g < folds.size(); ++g) {
    std::vector<std::size_t> mine;
    for (std::size_t j = 0; j < n; ++j) {
      const int i = std::max(walls[j].a, walls[j].b);
      if (i >= 0 && group[static_cast<std::size_t>(i)] == g) {
        mine.push_back(j);
      }
    }
    if (mine.empty()) {
      continue;
    }
    if (mine.size() == 1) {
      const std::size_t j = mine.front();
      const StreamWall &w = walls[j];
      const Lone lone = lone_wall(w);
      out.drive[j] = lone.drive;
      if (slopes) {
        out.by_dT[j][j] = lone.by_dT;
        out.by_rate_a[j][j] = lone.by_rate_a;
        out.by_rate_b[j][j] = lone.by_rate_b;
      }
      for (const bool side_a : {true, false}) {
        const int side = side_a ? w.a : w.b;
        if (side < 0) {
          continue;
        }
        const auto i = static_cast<std::size_t>(side);
        const double rate = side_a ? -w.rate_a : w.rate_b;
        out.rise[i] = rate * lone.drive;
        if (slopes) {
          out.rise_by_dT[i][j] = rate * lone.by_dT;
          out.rise_by_rate_a[i][j] = rate * lone.by_rate_a - (side_a ? lone.drive : 0.0);
          out.rise_by_rate_b[i][j] = rate * lone.by_rate_b + (side_a ? 0.0 : lone.drive);
        }
        const Lone::Part &part = side_a ? lone.part_a : lone.part_b;
        out.mean[i] = out.rise[i] * part.v;
        if (slopes) {
          out.mean_by_dT[i][j] = out.rise_by_dT[i][j] * part.v;
          out.mean_by_rate_a[i][j] =
              out.rise_by_rate_a[i][j] * part.v + out.rise[i] * part.by_rate_a;
          out.mean_by_rate_b[i][j] =
              out.rise_by_rate_b[i][j] * part.v + out.rise[i] * part.by_rate_b;
        }
      }
      continue;
    }
    // Folded, every stream is two: along the walls' first half, and along their
    // second read from its end. A wall that does not fit the directions joins
    // the one half to the other, and at the fold each stream goes over from its
    // one to its other.
    const int halves = folds[g] ? 2 : 1;
    std::vector<std::size_t> members;
    for (std::size_t i = 0; i < streams; ++i) {
      if (group[i] == g) {
        members.push_back(i);
      }
    }
    std::vector<std::size_t> place(2 * streams, 0);
    std::size_t forward = 0;
    std::size_t rows = 0;
    for (const int way : {1, -1}) {
      for (const std::size_t i : members) {
        for (int half = 0; half < halves; ++half) {
          if (turn[i] * (half == 0 ? 1 : -1) == way) {
            place[2 * i + static_cast<std::size_t>(half)] = rows++;
          }
        }
      }
      forward = way == 1 ? rows : forward;
    }
    const std::size_t W = slopes ? mine.size() : 0;  // columns by one wall's dT
    Matrix H(rows, rows + W + 2);
    std::vector<Matrix> dH;
    std::vector<std::pair<std::size_t, bool>> of;  // wall, by its side a
    for (std::size_t k = 0; k < mine.size(); ++k) {
      const StreamWall &w = walls[mine[k]];
      const bool fits = w.a < 0 || w.b < 0 ||
                        turn[static_cast<std::size_t>(w.a)] * (w.counterflow ? -1 : 1) ==
                            turn[static_cast<std::size_t>(w.b)];
      for (const bool side_a : {true, false}) {
        const int i = side_a ? w.a : w.b;
        const int other = side_a ? w.b : w.a;
        if (i < 0) {
          continue;
        }
        Matrix d(rows, rows + 1);
        for (int half = 0; half < halves; ++half) {
          const std::size_t row =
              place[2 * static_cast<std::size_t>(i) + static_cast<std::size_t>(half)];
          // Into the stream by 1 K of its own rise, of the far stream's, and of
          // the far side's temperature less its own.
          const double f = (row < forward ? 1.0 : -1.0) / halves;
          const double rate = side_a ? w.rate_a : w.rate_b;
          const double dT = side_a ? -w.dT : w.dT;
          H(row, row) -= rate * f;
          d(row, row) -= f;
          if (other >= 0) {
            const int far_half = fits ? half : 1 - half;
            const std::size_t far =
                place[2 * static_cast<std::size_t>(other) + static_cast<std::size_t>(far_half)];
            H(row, far) += rate * f;
            d(row, far) += f;
          } else {
            H(row, rows + W) += rate * f;
          }
          if (slopes) {
            H(row, rows + k) += side_a ? -rate * f : rate * f;
          }
          H(row, rows + W + 1) += rate * f * dT;
          d(row, rows) += f * dT;
        }
        if (slopes) {
          dH.push_back(std::move(d));
          of.emplace_back(mine[k], side_a);
        }
      }
    }
    const Doubling solved(std::move(H), std::move(dH), forward);

    // The streams' mean rises by the sources, at no rise where they enter.
    const Slice &s = solved.whole();
    const std::size_t sources = W + 2;
    Matrix rise(rows, sources);
    add_columns(rise, 0, s.M, rows, rows + sources);
    // and where the streams leave: the forward ones at the far end, A, the
    // others at the near one, B.
    Matrix leave(rows, sources);
    const auto leaving = [&](const Slice &of_s, std::size_t from, std::size_t to, Matrix &m) {
      for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t c = from; c < to; ++c) {
          m(i, c - from) = i < forward ? of_s.A(i, c) : of_s.B(i - forward, c);
        }
      }
    };
    leaving(s, rows, rows + sources, leave);
    std::vector<Matrix> drise;
    std::vector<Matrix> dleave;
    for (const Slice &t : solved.slopes()) {
      drise.emplace_back(rows, 1);
      add_columns(drise.back(), 0, t.M, rows, rows + 1);
      dleave.emplace_back(rows, 1);
      leaving(t, rows, rows + 1, dleave.back());
    }
    if (halves == 2) {
      // u = R1 v + p at the fold, v the other halves of the same streams there.
      std::vector<std::size_t> half_of(forward, 0);  // the backward row of the same
      for (const std::size_t i : members) {
        const std::size_t x = place[2 * i];
        const std::size_t y = place[2 * i + 1];
        half_of[std::min(x, y)] = std::max(x, y) - forward;
      }
      const auto folded = [&](const Matrix &R) {
        Matrix P(forward, forward);
        for (std::size_t i = 0; i < forward; ++i) {
          for (std::size_t j = 0; j < forward; ++j) {
            P(i, j) = R(i, forward + half_of[j]);
          }
        }
        return P;
      };
      std::vector<double> lack(forward, 0.0);
      for (std::size_t i = 0; i < forward; ++i) {
        lack[i] = s.A(i, rows + W);
        for (std::size_t j = 0; j < forward; ++j) {
          lack[i] += s.A(i, j);
        }
      }
      const Mesh mesh(folded(s.A), std::move(lack));
      Matrix u(forward, sources);
      add_columns(u, 0, s.A, rows, rows + sources);
      mesh.solve(u);
      const auto back = [&](const Matrix &m) {
        Matrix v(forward, m.cols);
        for (std::size_t i = 0; i < forward; ++i) {
          for (std::size_t c = 0; c < m.cols; ++c) {
            v(half_of[i], c) = m(i, c);
          }
        }
        return v;
      };
      const Matrix v = back(u);
      add_product(rise, 0, s.M, forward, v, 0, sources);
      // All leave at the near end, as their backward halves.
      const auto near_end = [&](Matrix &m, const Matrix &B, const Matrix &in, std::size_t c0) {
        for (std::size_t i = 0; i < forward; ++i) {
          for (std::size_t k = 0; k < forward; ++k) {
            for (std::size_t c = 0; c < m.cols; ++c) {
              m(forward + i, c) += B(i, forward + k) * in(k, c0 + c);
            }
          }
        }
      };
      near_end(leave, s.B, v, 0);
      for (std::size_t t = 0; t < drise.size(); ++t) {
        const Slice &d = solved.slopes()[t];
        Matrix du(forward, 1);
        add_columns(du, 0, d.A, rows, rows + 1);
        add_product(du, 0, d.A, forward, v, sources - 1, sources);
        mesh.solve(du);
        add_product(drise[t], 0, d.M, forward, v, sources - 1, sources);
        const Matrix dv = back(du);
        add_product(drise[t], 0, s.M, forward, dv, 0, 1);
        near_end(dleave[t], d.B, v, sources - 1);
        near_end(dleave[t], s.B, dv, 0);
      }
    }
    const auto between = [&](std::size_t j, const Matrix &m, std::size_t c) {
      double x = 0.0;
      for (const bool side_a : {true, false}) {
        const int i = side_a ? walls[j].a : walls[j].b;
        for (int half = 0; i >= 0 && half < halves; ++half) {
          const std::size_t row =
              place[2 * static_cast<std::size_t>(i) + static_cast<std::size_t>(half)];
          x += (side_a ? m(row, c) : -m(row, c)) / halves;
        }
      }
      return x;
    };
    for (const std::size_t i : members) {
      const std::size_t row = std::max(place[2 * i], halves == 2 ? place[2 * i + 1] : 0);
      out.rise[i] = leave(row, sources - 1);
      for (std::size_t k = 0; k < W; ++k) {
        out.rise_by_dT[i][mine[k]] = leave(row, k);
      }
      for (std::size_t t = 0; t < of.size(); ++t) {
        (of[t].second ? out.rise_by_rate_a : out.rise_by_rate_b)[i][of[t].first] = dleave[t](row, 0);
      }
      const auto along = [&](const Matrix &m, std::size_t c) {
        return halves == 2 ? 0.5 * (m(place[2 * i], c) + m(place[2 * i + 1], c)) : m(row, c);
      };
      out.mean[i] = along(rise, sources - 1);
      for (std::size_t k = 0; k < W; ++k) {
        out.mean_by_dT[i][mine[k]] = along(rise, k);
      }
      for (std::size_t t = 0; t < of.size(); ++t) {
        (of[t].second ? out.mean_by_rate_a : out.mean_by_rate_b)[i][of[t].first] = along(drise[t], 0);
      }
    }
    for (const std::size_t j : mine) {
      out.drive[j] = walls[j].dT + between(j, rise, sources - 1);
      for (std::size_t k = 0; k < W; ++k) {
        out.by_dT[j][mine[k]] = (mine[k] == j ? 1.0 : 0.0) + between(j, rise, k);
      }
      for (std::size_t t = 0; t < of.size(); ++t) {
        (of[t].second ? out.by_rate_a : out.by_rate_b)[j][of[t].first] = between(j, drise[t], 0);
      }
    }
  }
  return out;
}

}  // namespace combaero
