#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;

void printRoot(double x) {
    if (x > 0) {
        cout << "Positive Root: " << x << endl;
    }
}

void bairstow(double a[], int n, double r, double s, double tol, int maxIter) {
    double *b = new double[n+1];
    double *c = new double[n+1];

    while (n > 2) {
        int iter = 0;
        while (iter < maxIter) {
            b[n] = a[n];
            b[n-1] = a[n-1] + r*b[n];
            for (int i = n-2; i >= 0; i--) {
                b[i] = a[i] + r*b[i+1] + s*b[i+2];
            }

            c[n] = b[n];
            c[n-1] = b[n-1] + r*c[n];
            for (int i = n-2; i >= 0; i--) {
                c[i] = b[i] + r*c[i+1] + s*c[i+2];
            }

            double det = c[2]*c[2] - c[3]*c[1];
            if (fabs(det) < 1e-12) det = (det<0?-1e-12:1e-12);

            double dr = (-b[1]*c[2] + b[0]*c[3]) / det;
            double ds = (-b[0]*c[2] + b[1]*c[1]) / det;

            r += dr;
            s += ds;

            double denom_r = (fabs(r) < 1e-12 ? 1 : r);
            double denom_s = (fabs(s) < 1e-12 ? 1 : s);

            cout << fixed << setprecision(6);
            cout << "Iter " << setw(3) << iter+1 
                 << " | r=" << setw(10) << r 
                 << " s=" << setw(10) << s 
                 << " b3=" << setw(10) << b[3] 
                 << " b2=" << setw(10) << b[2] 
                 << " b1=" << setw(10) << b[1] 
                 << " b0=" << setw(10) << b[0]
                 << " delr=" << setw(12) << dr 
                 << " dels=" << setw(12) << ds
                 << " errs=" << setw(12) << fabs(dr/denom_r) 
                 << " errr=" << setw(12) << fabs(ds/denom_s) 
                 << endl;

            if (fabs(dr/r) < tol && fabs(ds/s) < tol) break;
            iter++;
        }

        double d = r*r + 4*s;
        if (d >= 0) {
            double x1 = (r + sqrt(d)) / 2;
            double x2 = (r - sqrt(d)) / 2;
            printRoot(x1);
            printRoot(x2);
        }

        for (int i=0; i<=n-2; i++) a[i] = b[i+2];
        n -= 2;
    }

    if (n == 2) {
        double d = a[1]*a[1] - 4*a[2]*a[0];
        if (d >= 0) {
            double x1 = (-a[1] + sqrt(d)) / (2*a[2]);
            double x2 = (-a[1] - sqrt(d)) / (2*a[2]);
            printRoot(x1);
            printRoot(x2);
        }
    }
    if (n == 1) {
        double x = -a[0] / a[1];
        printRoot(x);
    }

    delete[] b;
    delete[] c;
}

int main() {
    cout << "Equation 1: f(x) = x^3 + x^2 - 4x - 4\n";
    double a1[] = {-4, -4, 1, 1}; 
    bairstow(a1, 3, 0.5, -1, 1e-5, 100);

    cout << "\nEquation 2: f(x) = x^3 - 0.5x^2 + 4x - 2\n";
    double a2[] = {-2, 4, -0.5, 1};
    bairstow(a2, 3, 0.5, -1, 1e-5, 100);

    return 0;
}
