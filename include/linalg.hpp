#include <cassert>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;

using i64 = long long;

template <typename T> struct Vector {
  int n;
  vector<T> v;
  Vector(int n) : n(n), v(n) {}

  T &operator[](int i) { return v[i]; }

  const T &operator[](int i) const { return v[i]; }
  const void print() {
    cout << "[";
    for (int i = 0; i < n; i++) {
      cout << v[i];
      if (i + 1 < n)
        cout << ", ";
    }
    cout << "]\n";
  }
};

template <typename Type> struct Matrix {
  int m;
  int n;
  Type total_norms;
  Type frobenuis;

  vector<vector<Type>> M;
  vector<Type> norms;
  Matrix(int m, int n)
      : n(n), m(m), total_norms(0.0f), frobenuis(0.0f),
        M(m, vector<Type>(n, 0.0f)), norms(m, 0.0f) {}

  vector<Type> &operator[](int i) { return M[i]; }
  const vector<Type> &operator[](int i) const { return M[i]; }
  Matrix &operator=(const Matrix &other) {
    if (this == &other) {
      return *this;
    }
    m = other.m;
    n = other.n;
    M = other.M;
    return *this;
  }

  void print() const {
    cout << '[';
    for (int i = 0; i < m; ++i) {
      if (i > 0) {
        cout << ",\n ";
      }
      cout << '[';
      for (int j = 0; j < n; ++j) {
        cout << M[i][j];
        if (j + 1 < n) {
          cout << ", ";
        }
      }
      cout << ']';
    }
    cout << "]\n";
  }

  Matrix T() const {
    Matrix t(n, m);
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        t[j][i] = M[i][j];
      }
    }
    return t;
  }

  Matrix Inv() {
    if (m != n) {
      throw runtime_error("Matrix is not square");
    }
    Matrix A = *this;
    Matrix Identity = Matrix(n, n);
    for (int i = 0; i < n; i++) {
      Identity[i][i] = 1.0f;
    }
    // eliminate so that we want to get it upper triangle pivot[i][j], c = 1 /
    // a[i + 1][j]. (a[i + 1][j] * c  - a[i][i]), a[i][i] /= a[i][i];
    for (int i = 0; i < n; i++) {
      int pivot = i;
      for (int j = i + 1; j < n; j++) {
        if (abs(A[j][i]) > abs(A[pivot][i])) {
          pivot = j;
        }
      }

      if (abs(A[pivot][i]) < 1e-12) {
        throw runtime_error("Matirx is singular");
      }

      swap(A[i], A[pivot]);
      swap(Identity[i], Identity[pivot]);

      Type norm = A[i][i];
      for (int j = 0; j < n; j++) {
        A[i][j] /= norm;
        Identity[i][j] /= norm;
      }

      // Eliminate
      for (int k = 0; k < n; k++) {
        if (k == i)
          continue;
        Type c = A[k][i];
        for (int j = 0; j < n; j++) {
          A[k][j] -= c * A[i][j];
          Identity[k][j] -= c * Identity[i][j];
        }
      }
    }
    return Identity;
  }

  const Type Sl2_norm(int j) const {
    Type sz = 0.0f;
    for (int i = 0; i < (int)n; i++) {
      sz += (M[j][i] * M[j][i]);
    }
    return sz;
  }

  const Type SFrobenius() {
    Type frobenuis = 0.0f;
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        frobenuis += M[i][j] * M[i][j];
      }
    }
    return frobenuis;
  }

  void compute_norms() {
    for (int i = 0; i < m; i++) {
      norms[i] = Sl2_norm(i);
      total_norms += norms[i];
    }
  }
};

template <typename T> T Error(T A_frob, T B_frob) {
  T error = A_frob - B_frob;
  return error * error;
}

template <typename T>
T norms_sum(const vector<T> &Anorms, const vector<T> &Bnorms, int idx) {
  T S = 0.0f;
  for (int i = 0; i < idx; i++) {
    S += Anorms[i] * Bnorms[i];
  }
  return S;
}

template <typename T>
vector<T> Prob(const vector<T> &Anorms, const vector<T> &Bnorms, int idx) {
  T S = norms_sum(Anorms, Bnorms, idx);
  assert(S > 0.0f);
  vector<T> P(idx, 0.0f);
  for (int i = 0; i < idx; i++) {
    P[i] = (Anorms[i] * Bnorms[i]) / S;
  }
  return P;
}

template <typename T>
T frobenius_diff_sq(const Matrix<T> &X, const Matrix<T> &Y) {
  assert(X.m == Y.m && X.n == Y.n);
  T total = 0.0f;
  for (int i = 0; i < X.m; ++i) {
    for (int j = 0; j < X.n; ++j) {
      T diff = X[i][j] - Y[i][j];
      total += diff * diff;
    }
  }
  return total;
}

template <typename T>
T difference_norm(const Vector<T> &c, const Vector<T> &r) {
  assert(c.n == r.n);
  T sum = 0.0f;
  for (int i = 0; i < c.n; i++) {
    T diff = c[i] - r[i];
    sum += diff * diff;
  }
  return sqrt(sum);
}

template <typename T> Matrix<T> operator&(Vector<T> &c, Vector<T> &r) {
  assert(c.n != 0 && r.n != 0);
  int m = c.n;
  int n = r.n;
  Matrix<T> R_1(m, n);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      R_1[i][j] = c[i] * r[j];
    }
  }
  return R_1;
}

template <typename T> T operator*(Vector<T> &r, Vector<T> &c) {
  assert(r.n == c.n);
  T ans = 0.0f;
  for (int i = 0; i < r.n; i++) {
    ans += r[i] * c[i];
  }
  return ans;
}

template <typename T>
Matrix<T> operator*(const Matrix<T> &A, const Matrix<T> &B) {
  assert(A.n == B.m);
  Matrix<T> AB(A.m, B.n);
  for (int i = 0; i < A.m; i++) {
    for (int k = 0; k < A.n; k++) {
      T a = A[i][k];
      for (int j = 0; j < B.n; j++) {
        AB[i][j] += a * B[k][j];
      }
    }
  }
  return AB;
}

template <typename T>
Vector<T> operator*(const Matrix<T> &A, const Vector<T> &x) {
  assert(A.n == x.n);
  Vector<T> b(A.m);
  for (int i = 0; i < A.m; i++) {
    T sum = 0.0f;
    for (int j = 0; j < A.n; j++) {
      sum += A[i][j] * x[j];
    }
    b[i] = sum;
  }
  return b;
}

template <typename T>
Vector<T> operator+(const Vector<T> &c, const Vector<T> &r) {
  assert(c.n == r.n);
  Vector<T> res(c.n);
  for (int i = 0; i < c.n; i++) {
    res[i] = c[i] + r[i];
  }
  return res;
}

template <typename T>
Matrix<T> operator+(const Matrix<T> &C, const Matrix<T> &R) {
  assert(C.m == R.m && C.n == R.n);
  Matrix<T> CR(C.m, C.n);
  for (int i = 0; i < C.m; i++) {
    for (int j = 0; j < C.n; j++) {
      CR[i][j] = C[i][j] + R[i][j];
    }
  }
  return CR;
}

template <typename T>
Matrix<T> operator-(const Matrix<T> &C, const Matrix<T> &R) {
  assert(C.m == R.m && C.n == R.n);
  Matrix<T> CR(C.m, C.n);
  for (int i = 0; i < C.m; i++) {
    for (int j = 0; j < C.n; j++) {
      CR[i][j] = C[i][j] - R[i][j];
    }
  }
  return CR;
}

template <typename T> Vector<T> operator-(const T n, Vector<T> &v) {
  for (int i = 0; i < v.n; i++) {
    v[i] = n - v[i];
  }
  return v;
}

template <typename T> Vector<T> operator-(Vector<T> &v, const T n) {
  for (int i = 0; i < v.n; i++) {
    v[i] -= n;
  }
  return v;
}

template <typename T> Vector<T> operator/(Vector<T> &v, const T n) {
  for (int i = 0; i < v.n; i++) {
    v[i] /= n;
  }
  return v;
}

template <typename T> Vector<T> operator*(const T n, Vector<T> &v) {
  for (int i = 0; i < v.n; i++) {
    v[i] *= n;
  }
  return v;
}

template <typename T> Matrix<T> operator-(const T n, Matrix<T> &A) {
  for (int i = 0; i < A.m; i++) {
    for (int j = 0; j < A.n; j++) {
      A[i][j] = n - A[i][j];
    }
  }
  return A;
}

template <typename T> Matrix<T> operator-(Matrix<T> &A, const T n) {
  for (int i = 0; i < A.m; i++) {
    for (int j = 0; j < A.n; j++) {
      A[i][j] -= n;
    }
  }
  return A;
}

template <typename T> Matrix<T> operator/(Matrix<T> &A, const T n) {
  for (int i = 0; i < A.m; i++) {
    for (int j = 0; j < A.n; j++) {
      A[i][j] /= n;
    }
  }
  return A;
}

template <typename T> Matrix<T> operator*(const T n, Matrix<T> &A) {
  for (int i = 0; i < A.m; i++) {
    for (int j = 0; j < A.n; j++) {
      A[i][j] *= n;
    }
  }
  return A;
}

template <typename T>
Vector<T> rank_one_change(Matrix<T> &A, Matrix<T> &A_inv, Vector<T> &b,
                          Vector<T> &u, Vector<T> &v, T sign) {
  Vector<T> x(A.m);
  // x =  A^-1 b + u(v^t x)
  // x = w + (alpha)z, alpha = v^t x;
  // alpha = v^t w / (1 - v^t z)
  // x = [A^-1 + A^-1 u v^t A^-1 / 1 - v^T A-1 u]b
  Matrix<T> uv = u & v;
  Vector<T> w = A_inv * b;
  Vector<T> z = A_inv * u;
  T vz = v * z;

  Matrix<T> top = ((A_inv * uv * A_inv));
  T bottom = 1 - sign * vz;

  Matrix<T> low_change_inverse = top / bottom;
  Matrix<T> sum = A_inv + (sign * low_change_inverse);

  x = sum * b;
  return x;
}

template <typename T>
Vector<T> rank_k_change(Matrix<T> &A, Matrix<T> &A_inv, const Matrix<T> I,
                        Vector<T> &b, Matrix<T> &U, Matrix<T> &V_T, T sign) {
  Vector<T> x(A.m);
  // x = A^-1 b + A^-1 U V^t x
  // x = w + Z (alpha) , alpha = V^t x
  // x = [A^-1 + A^-1 V (I - V^t A^-1 U)^-1 V^t A^-1]b
  Matrix<T> Z = A_inv * U;
  Matrix<T> left = A_inv * U;
  Matrix<T> V_TZ = V_T * Z;
  Matrix<T> middle = (I - sign * V_TZ).Inv();
  Matrix<T> right = V_T * A_inv;

  Matrix<T> sum = A_inv + sign * left * middle * right;

  x = sum * b;
  return x;
}
include<vector>
