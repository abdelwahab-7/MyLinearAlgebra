#pragma once

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

template <typename T> struct Vector {
  int n;
  vector<T> v;
  Vector(int n) : n(n), v(n) {}

  T &operator[](int i) { return v[i]; }

  const T &operator[](int i) const { return v[i]; }

  void print() {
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
      : m(m), n(n), total_norms(0.0f), frobenuis(0.0f),
        M(m, vector<Type>(n, 0.0f)), norms(m, 0.0f) {}

  vector<Type> &operator[](int i) { return M[i]; }
  const vector<Type> &operator[](int i) const { return M[i]; }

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
