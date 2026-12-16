#include "../include/linalg.hpp"

int main() {

  Vector<double> x(3);

  x[0] = 1.0;
  x[1] = 2.0;
  x[2] = 3.0;

  cout << "Vector x:\n";
  x.print();

  Matrix<double> A(3, 3);

  A[0][0] = 2.0;
  A[0][1] = 1.0;
  A[0][2] = 0.0;
  A[1][0] = 1.0;
  A[1][1] = 3.0;
  A[1][2] = 1.0;
  A[2][0] = 0.0;
  A[2][1] = 1.0;
  A[2][2] = 2.0;

  cout << "\nMatrix A:\n";
  A.print();

  Matrix<double> A_T = A.T();

  cout << "\nTranspose of A:\n";
  A_T.print();

  Matrix<double> A_inv = A.Inv();

  cout << "\nInverse of A:\n";
  A_inv.print();

  cout << "\nSquared L2 norm of row 0: " << A.Sl2_norm(0) << '\n';

  cout << "Squared Frobenius norm: " << A.SFrobenius() << '\n';

  A.compute_norms();

  cout << "\nTotal squared row norms: " << A.total_norms << '\n';

  return 0;
}
