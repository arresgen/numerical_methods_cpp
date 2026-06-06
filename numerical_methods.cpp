#include <iostream>
#include <cstdio>
#include <cmath>
#include <limits>
#include <algorithm>
using namespace std;

class NumericalMethodsMidterm {
    private:
        int terms;
        double* coefficients;
        char equation_choice;
    public:
        NumericalMethodsMidterm();
        void chooseEquation();
        void createEquation(char choice);
        double f(double x);
        double df(double x);
        void bisection(double initial_guess, int decimal_digits);
        void regula_falsi(double initial_guess, int decimal_digits);
        void MOSS(double initial_guess, int decimal_digits);
        void secant(double initial_guess, int decimal_digits);
        void newton_raphson(double initial_guess, int decimal_digits);
        void muller(double initial_guess, int decimal_digits);
        void bairstow(double x, double y, int decimal_digits);
        void cholesky(double a[3][4], int decimal_digits);
        void crout(double a[3][4], int decimal_digits);
        void doolittle(double a[3][4], int decimal_digits);
        void gauss_jacobi(double a[3][4], double x, double y, double z, int decimal_digits);
        void gauss_seidel(double a[3][4], double x, double y, double z, int decimal_digits);
};

class NumericalMethodsFinals {
    private:
    	NumericalMethodsMidterm& nm;
        double determinant(double m[3][3]);
        void sort(double* x, double* y, int size);
        int dd(double x, int d);
    public:
    	NumericalMethodsFinals(NumericalMethodsMidterm& nm) : nm(nm) {}
    	double f(double x) { return nm.f(x); }
        double df(double x) { return nm.df(x); }
        void linear_regression(int n, double x[100], double y[100]);
        void quadratic_regression(int n, double x[100], double y[100]);
        void lagrange_interpolation(int n, double x[100], double y[100], int order, double find_y);
        void newton_interpolation(int n, double x[100], double y[100], int order, double find_y);
        void trapezoidal_rule(double a, double b, int n, int d);
        void romberg_integration(double a, double b, int num, int d);
        void one_third_simpsons_rule(double a, double b, int n, int d);
        void three_eighth_simpsons_rule(double a, double b, int n, int d);
        void booles_rule(double a, double b, int n, int d);
        void trapezoidal_rule_plus_truncation_error(double a, double b, int n, int d);
        void one_third_simpsons_plus_truncation_error(double a, double b, int n, int d);
        void three_eighth_simpsons_plus_truncation_error(double a, double b, int n, int d);
        void booles_rule_plus_truncation_error(double a, double b, int n, int d);
        void forward_divided_difference(double x, double h1, double h2, int d);
        void fdd_plus_richardson_extrapolation(double x, double h1, double h2, int d);
        void backward_divided_difference(double x, double h1, double h2, int d);
        void bdd_plus_richardson_extrapolation(double x, double h1, double h2, int d);
        void central_divided_difference(double x, double h1, double h2, int d);
        void cdd_plus_richardson_extrapolation(double x, double h1, double h2, int d);
};

NumericalMethodsMidterm::NumericalMethodsMidterm() : terms(0) {
    coefficients = new double[100];
}

void NumericalMethodsMidterm::bisection(double initial_guess, int decimal_digits) {
    double x = initial_guess, prev = f(x), xL = 0, xU = 0;
    int count = 0;

    if (prev == 0) {
        cout << "Root: " << x;
        return;
    }
    else {
        while (true) {
            x++;
            double curr = f(x);
            if (prev * curr < 0) {
                xL = x - 1;
                xU = x;
                break;
            }
            else if (f(x) == 0) {
                cout << "Root: " << x;
                return;
            }
            else if (count == 1000) {
                cout << "\nInvalid guess.";
                return;
            }
            prev = curr;
            count++;
        }
    }

    printf("%-10s | %-10s\n", "x", "f(x)");
    printf("------------------------------\n");
    for (int i = xL - 1; i < xU + 1; i++) {
        printf("%-10d | %-10.*f\n", i, decimal_digits, f(i));
    }

    double x2;
    double multiplier = pow(10.0, decimal_digits);
    cout << endl;
    printf("%-10s | %-10s | %-10s | %-10s | %-10s\n", "xL", "xU", "x2", "f(x2)", "Ea");
    cout << "-----------------------------------------------------------------\n";
    do {
        printf("%-10.*f | %-10.*f | ", decimal_digits, xL, decimal_digits, xU);

        x2 = (xL + xU) / 2;
        double temp = round(x2 * multiplier) / multiplier;
        x2 = temp;
        printf("%-10.*f | ", decimal_digits, x2);
        if (f(x2) > 0) {
            printf("%-10.*f | %-10.*f\n", decimal_digits, f(x2), decimal_digits, abs(x2 - xU));
            if (abs(x2 - xU) <= 1 / multiplier) break;
            xU = x2;
        }
        else if (f(x2) < 0) {
            printf("%-10.*f | %-10.*f\n", decimal_digits, f(x2), decimal_digits, abs(x2 - xL));
            if (abs(x2 - xL) <= 1 / multiplier) break;
            xL = x2;
        }

    } while (true);
}

void NumericalMethodsMidterm::regula_falsi(double initial_guess, int decimal_digits) {
    double x = initial_guess, prev = f(x), xL = 0, xU = 0;
    int count = 0;

    if (prev == 0) {
        cout << "Root: " << x;
        return;
    }
    else {
        while (true) {
            x++;
            double curr = f(x);
            if (prev * curr < 0) {
                xL = x - 1;
                xU = x;
                break;
            }
            else if (curr == 0) {
                cout << "Root: " << x;
                return;
            }
            else if (count == 1000) {
                cout << "\nInvalid guess.";
                return;
            }
            prev = curr;
            count++;
        }
    }

    printf("%-10s | %-10s\n", "x", "f(x)");
    printf("------------------------------\n");
    for (int i = xL - 1; i < xU + 1; i++) {
        printf("%-10d | %-10.4f\n", i, f(i));
    }

    double x2;
    double multiplier = pow(10.0, decimal_digits);
    cout << endl;
    printf("%-10s | %-10s | %-10s | %-10s | %-10s\n", "xL", "xU", "x2", "f(x2)", "Ea");
    cout << "-----------------------------------------------------------------\n";
    do {
        printf("%-10.*f | %-10.*f | ", decimal_digits, xL, decimal_digits,  xU);

        x2 = ((xL * f(xU)) - (xU * f(xL))) / (f(xU) - f(xL));
        double temp = round(x2 * multiplier) / multiplier;
        x2 = temp;
        printf("%-10.*f | ", decimal_digits, x2);
        if (f(x2) > 0) {
            printf("%-10.*f | %-10.*f\n", decimal_digits, f(x2), decimal_digits, abs(x2 - xU));
            if (abs(x2 - xU) <= 1 / multiplier) break;
            xU = x2;
        }
        else if (f(x2) < 0) {
            printf("%-10.*f | %-10.*f\n", decimal_digits, f(x2), decimal_digits, abs(x2 - xL));
            if (abs(x2 - xL) <= 1 / multiplier) break;
            xL = x2;
        }
    } while (true);
}

void NumericalMethodsMidterm::MOSS(double initial_guess, int decimal_digits) {
    double x = initial_guess, prev = f(x), xL = 0, xU = 0;
    int count = 0;

    if (prev == 0) {
        cout << "Root: " << x;
        return;
    }
    else {
        while (true) {
            x++;
            double curr = f(x);
            if (prev * curr < 0) {
                xL = x - 1;
                xU = x;
                break;
            }
            else if (curr == 0) {
                cout << "Root: " << x;
                return;
            }
            else if (count == 1000) {
                cout << "\nInvalid guess.";
                return;
            }
            prev = curr;
            count++;
        }
    }

    double x0 = xL;
    double xNext;
    int iterations = 0;

    do {
        xNext = x0 - (f(x0) / df(x0));
        if(abs(xNext - x0) < 0.0001) break;
        x0 = xNext;
        iterations++;
    } while (iterations < 1000);

    double multiplier = pow(10.0, 4);
    xNext = round(xNext * multiplier) / multiplier;
    cout << "Root: " << xNext << endl;
    cout << "Iterations: " << iterations;
}

void NumericalMethodsMidterm::secant(double initial_guess, int decimal_digits) {
    double x = initial_guess, prev = f(x), xL = 0, xU = 0;
    int count = 0;

    if (prev == 0) {
        cout << "Root: " << x;
        return;
    }
    else {
        while (true) {
            x++;
            double curr = f(x);
            if (prev * curr < 0) {
                xL = x - 1;
                xU = x;
                break;
            }
            else if (curr == 0) {
                cout << "Root: " << x;
                return;
            }
            else if (count == 1000) {
                cout << "\nInvalid guess.";
                return;
            }
            prev = curr;
            count++;
        }
    }

    printf("%-10s | %-10s\n", "x", "f(x)");
    printf("------------------------------\n");
    for (int i = xL - 1; i < xU + 1; i++) {
        printf("%-10d | %-10.*f\n", i, decimal_digits, f(i));
    }

    double x2;
    double multiplier = pow(10.0, decimal_digits);
    cout << endl;
    printf("%-10s | %-10s | %-10s\n", "xL", "xU", "x2");
    cout << "--------------------------------------------\n";
    do {
        printf("%-10.*f | %-10.*f | ", decimal_digits, xL, decimal_digits, xU);

        x2 = ((xL * f(xU)) - (xU * f(xL))) / (f(xU) - f(xL));
        double temp = round(x2 * multiplier) / multiplier;
        x2 = temp;
        xL = xU;
        xU = x2;
        printf("%-10.*f\n", decimal_digits, x2);
    } while (f(xU) != f(xL));
}

void NumericalMethodsMidterm::newton_raphson(double initial_guess, int decimal_digits) {
    double x = initial_guess;
    int count = 1;

    double x2;
    double multiplier = pow(10.0, decimal_digits);
    cout << endl;
    printf("%-10s | %-10s | %-10s | %-10s\n", "Iteration", "x", "x2", "Ea");
    cout << "---------------------------------------------------\n";
    do {
        printf("%-10d | %-10.*f | ", count, decimal_digits, x);

        x2 = x - (f(x) / df(x));
        double temp = round(x2 * multiplier) / multiplier;
        x2 = temp;
        printf("%-10.*f | ", decimal_digits, x2);
        printf("%-10.*f\n", decimal_digits, abs(x2 - x));
        if (abs(x2 - x) <= 1 / multiplier) break;
        x = x2;
        count++;
    } while (true);
}

void NumericalMethodsMidterm::muller(double initial_guess, int decimal_digits) {
    double w = initial_guess, prev = f(w), x = 0, y = 0, z = 0;
    int count = 0;

    if (prev == 0) {
        cout << "Root: " << w;
        return;
    }
    else {
        while (true) {
            w++;
            double curr = f(w);
            if (prev * curr < 0) {
                x = w - 2;
                y = w - 1;
                z = w;
                break;
            }
            else if (curr == 0) {
                cout << "Root: " << w;
                return;
            }
            else if (count == 1000) {
                cout << "\nInvalid guess.";
                return;
            }
            prev = curr;
            count++;
        }
    }

    printf("%-10s | %-10s\n", "x", "f(x)");
    printf("------------------------------\n");
    for (int i = w - 2; i < w + 1; i++) {
        printf("%-10d | %-10.*f\n", i, decimal_digits, f(i));
    }

    double h0, h1, g0, g1, a, b, c, D, x0;
    double multiplier = pow(10.0, decimal_digits);
    cout << endl;
    printf("%-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s\n", "x", "y", "z", "f(x)", "f(y)", "f(z)", "x0", "Ea");
    cout << "------------------------------------------------------------------------------------------------------\n";
    do {
        printf("%-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | ", decimal_digits, x, decimal_digits, y, decimal_digits, z, decimal_digits, f(x), decimal_digits, f(y), decimal_digits, f(z));

        h0 = y - x;
        h1 = z - y;
        g0 = (f(y) - f(x)) / (y - x);
        g1 = (f(z) - f(y)) / (z - y);

        a = (g1 - g0) / (h1 + h0);
        b = (a * h1) + g1;
        c = f(z);
        D = sqrt((b * b) - (4 * a * c));
        double temp2 = round(D * multiplier) / multiplier;
        D = temp2;
        double Max = max(abs(b + D), abs(b - D));
        x0 = z + ((-2 * c) / Max);

        double temp1 = round(x0 * multiplier) / multiplier;
        x0 = temp1;

        printf("%-10.*f | %-10.*f%\n", decimal_digits, x0, decimal_digits, abs((x0 - z) / x0) * 100);
        if (abs((x0 - z) / x0) == 0) break;

        x = y;
        y = z;
        z = x0;
    } while (true);
}

void NumericalMethodsMidterm::bairstow(double x, double y, int decimal_digits) {
    double tolerance;
    cout << "Tolerance: ";
    cin >> tolerance;

    if (terms < 3) {
        cout << "Polynomial should be at least highest degree (term) to 3 in order to work.";
        return;
    }
    double r = x, s = y;
    int iteration = 1;
    double b[terms+1], c[terms+1];
    double multiplier = pow(10.0, decimal_digits);

    printf("%-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s\n",
            "Iteration", "r", "s", "delta_r", "delta_s", "r*", "s*", "Er", "Es");
    cout << "---------------------------------------------------------------------------\n";

    do {
        for (int i = terms; i >= 0; i--) {
            if (i == terms) b[i] = coefficients[i];
            else if (i == terms - 1) b[i] = coefficients[i] + (r * b[i+1]);
            else b[i] = coefficients[i] + (r * b[i+1]) + (s * b[i+2]);
        }
        for (int i = terms; i > 0; i--) {
            if (i == terms) c[i] = b[i];
            else if (i == terms - 1) c[i] = b[i] + (r * b[i+1]);
            else c[i] = b[i] + (r * b[i+1]) + (s * b[i+2]);
        }


        double denominator = (c[2] * c[2]) - (c[3] * c[1]);
        if (abs(denominator) < 1e-14) {
            cout << "Division by zero detected. Try another initial guesses.";
            return;
        }

        double delta_r = ((-b[1] * c[2]) - (-b[0] * c[3])) / denominator;
        double delta_s = ((-b[0] * c[2]) - (-b[1] * c[3])) / denominator;

        delta_r = round(delta_r * multiplier) / multiplier;
        delta_s = round(delta_s * multiplier) / multiplier;

        double new_r = r + delta_r;
        double new_s = s + delta_s;
        double Er = (abs(delta_r) / abs(new_r)) * 100;
        double Es = (abs(delta_s) / abs(new_s)) * 100;

        printf("%-10d | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f\n",
                iteration,
                decimal_digits, r,
                decimal_digits, s,
                decimal_digits, delta_r,
                decimal_digits, delta_s,
                decimal_digits, new_r,
                decimal_digits, new_s,
                decimal_digits, Er,
                decimal_digits, Es);

        if (Er <= tolerance && Es <= tolerance) break;

        r = new_r;
        s = new_s;
        iteration++;
    } while (true);

    double discriminant = (r * r) + (4 * s);

    if (discriminant < 0) {

        cout << "\nComplex Roots Found:\n";
        double temp = sqrt(-discriminant) / 2;
        temp = round(temp * multiplier) / multiplier;
        cout << "Root 1: " << r/2 << " + " << temp << "i\n";
        cout << "Root 2: " << r/2 << " - " << temp << "i\n";
    }
    else {
        double x1 = (r + sqrt(discriminant)) / 2;
        double x2 = (r - sqrt(discriminant)) / 2;

        cout << "\nRoot 1: " << x1 << endl;
        cout << "Root 2: " << x2 << endl;
    }

    int new_terms = terms - 2;

    for (int i = 0; i <= new_terms; i++) {
        coefficients[i] = b[i + 2];
    }

    terms = new_terms;

    if (terms > 2) {
        bairstow(0.0, 0.0, decimal_digits);
    }
    else if (terms == 2) {
        double a = coefficients[2];
        double bq = coefficients[1];
        double c = coefficients[0];

        double D = bq*bq - 4*a*c;

        if (D >= 0) {
            cout << "\nRemaining Root 1: " << (-bq + sqrt(D)) / (2*a);
            cout << "\nRemaining Root 2: " << (-bq - sqrt(D)) / (2*a);
        } else {
            cout << "\nRemaining Root 1: " << -bq/(2*a) << " + " << sqrt(-D)/(2*a) << "i";
            cout << "\nRemaining Root 2: " << -bq/(2*a) << " - " << sqrt(-D)/(2*a) << "i";
        }
    }
    else if (terms == 1) {
        cout << "\nRemaining Root: " << -coefficients[0] / coefficients[1];
    }
}

void NumericalMethodsMidterm::cholesky(double a[3][4], int decimal_digits) {
    double L[3][3];
    double LT[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            L[i][j] = 0;
            LT[i][j] = 0;
        }
    }

    LT[0][0] = L[0][0] = sqrt(a[0][0]);
    L[1][0] = a[1][0] / L[0][0];
    L[2][0] = a[2][0] / L[0][0];
    LT[0][1] = a[0][1] / LT[0][0];
    L[1][1] = LT[1][1] = sqrt(a[1][1] - (L[1][0] * LT[0][1]));
    L[2][1] = (a[2][1] - (L[2][0] * LT[0][1])) / L[1][1];
    LT[0][2] = a[0][2] / L[0][0];
    LT[1][2] = (a[1][2] - (L[1][0] * LT[0][2])) / L[1][1];
    L[2][2] = LT[2][2] = sqrt(a[2][2] - ((L[2][0] * LT[0][2]) + (L[2][1] * LT[1][2])));

    cout << "L: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, L[i][j]);
        }
        cout << " |\n";
    }

    cout << "LT: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, LT[i][j]);
        }
        cout << "|\n";
    }

    double y1, y2, y3;
    y1 = a[0][3] / L[0][0];
    y2 = (a[1][3] - (L[1][0] * y1)) / L[1][1];
    y3 = (a[2][3] - ((L[2][0] * y1) + (L[2][1] * y2))) / L[2][2];

    double x, y, z;
    z = y3 / LT[2][2];
    y = (y2 - (LT[1][2] * z)) / LT[1][1];
    x = (y1 - ((y * LT[0][1]) + (z * LT[0][2]))) / LT[0][0];

    cout << "X: " << x << endl;
    cout << "Y: " << y << endl;
    cout << "Z: " << z << endl;
}

void NumericalMethodsMidterm::crout(double a[3][4], int decimal_digits) {
    double L[3][3];
    double U[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            L[i][j] = 0;
            if (i == j) U[i][j] = 1;
            else U[i][j] = 0;
        }
    }

    L[0][0] = a[0][0];
    L[1][0] = a[1][0];
    L[2][0] = a[2][0];
    U[0][1] = a[0][1] / L[0][0];
    U[0][2] = a[0][2] / L[0][0];
    L[1][1] = a[1][1] - (L[1][0] * U[0][1]);
    L[2][1] = a[2][1] - (L[2][0] * U[0][1]);
    U[1][2] = (a[1][2] - (L[1][0] * U[0][2])) / L[1][1];
    L[2][2] = a[2][2] - ((L[2][0] * U[0][2]) + (L[2][1] * U[1][2]));

    cout << "L: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, L[i][j]);
        }
        cout << "|\n";
    }

    cout << "U: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, U[i][j]);
        }
        cout << "|\n";
    }

    double y1, y2, y3;
    y1 = a[0][3] / L[0][0];
    y2 = (a[1][3] - (L[1][0] * y1)) / L[1][1];
    y3 = (a[2][3] - ((L[2][0] * y1) + (L[2][1] * y2))) / L[2][2];

    double x, y, z;
    z = y3;
    y = y2 - (U[1][2] * z);
    x = y1 - ((U[0][1] * y) + U[0][2] * z);

    cout << "X: " << x << endl;
    cout << "Y: " << y << endl;
    cout << "Z: " << z << endl;
}

void NumericalMethodsMidterm::doolittle(double a[3][4], int decimal_digits) {
    double L[3][3];
    double U[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            U[i][j] = 0;
            if (i == j) L[i][j] = 1;
            else L[i][j] = 0;
        }
    }

    U[0][0] = a[0][0];
    U[0][1] = a[0][1];
    U[0][2] = a[0][2];
    L[1][0] = a[1][0] / U[0][0];
    L[2][0] = a[2][0] / U[0][0];
    U[1][1] = a[1][1] - (L[1][0] * U[0][1]);
    U[1][2] = a[1][2] - (L[1][0] * U[0][2]);
    L[2][1] = (a[2][1] - (L[2][0] * U[0][1])) / U[1][1];
    U[2][2] = a[2][2] - ((L[2][0] * U[0][2]) + (L[2][1] * U[1][2]));

    cout << "L: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, L[i][j]);
        }
        cout << "|\n";
    }

    cout << "U: \n";
    for (int i = 0; i < 3; i++) {
        cout << "| ";
        for (int j = 0; j < 3; j++) {
            printf("%-10.*f", decimal_digits, U[i][j]);
        }
        cout << "|\n";
    }

    double y1, y2, y3;
    y1 = a[0][3] / L[0][0];
    y2 = (a[1][3] - (L[1][0] * y1)) / L[1][1];
    y3 = (a[2][3] - ((L[2][0] * y1) + (L[2][1] * y2))) / L[2][2];

    double x, y, z;
    z = y3 / U[2][2];
    y = (y2 - (U[1][2] * z)) / U[1][1];
    x = (y1 - ((U[0][1] * y) + U[0][2] * z)) / U[0][0];

    cout << "X: " << x << endl;
    cout << "Y: " << y << endl;
    cout << "Z: " << z << endl;
}

void NumericalMethodsMidterm::gauss_jacobi(double a[3][4], double x, double y, double z, int decimal_digits) {
    double x1 = x, x2 = y, x3 = z;
    int max_iterations = 1000;

    double tolerance;
    cout << "Tolerance: ";
    cin >> tolerance;

    for (int i = 0; i < 3; i++) {
        double highest = fabs(a[i][i]);
        int temp = i;
        for (int j = i + 1; j < 3; j++) {
            if (fabs(a[j][i] > fabs(highest))) {
                highest = a[j][i];
                temp = j;
            }
        }
        if (i != temp) {
            for (int j = 0; j < 4; j++) {
                swap(a[i][j], a[temp][j]);
            }
        }
    }

    cout << "Arranged equation:\n";
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 4; j++) {
            printf("%-10.*f", decimal_digits, a[i][j]);
        }
        cout << endl;
    }

    double x1_temp, x2_temp, x3_temp;
    int iteration = 1;
    printf("%-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s\n",
        "Iteration", "x1", "x2", "x3", "new_x1", "new_x2", "new_x3", "Ex1", "Ex2", "Ex3");
    do {
        x1_temp = (a[0][3] - ((a[0][1] * x2) + (a[0][2] * x3))) / a[0][0];
        x2_temp = (a[1][3] - ((a[1][0] * x1) + (a[1][2] * x3))) / a[1][1];
        x3_temp = (a[2][3] - ((a[2][0] * x1) + (a[2][1] * x2))) / a[2][2];

        printf("%-10d | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f\n",
            iteration,
            decimal_digits, x1,
            decimal_digits, x2,
            decimal_digits, x3,
            decimal_digits, x1_temp,
            decimal_digits, x2_temp,
            decimal_digits, x3_temp,
            decimal_digits, abs(x1_temp - x1),
            decimal_digits, abs(x2_temp - x2),
            decimal_digits, abs(x3_temp - x3));

        if (abs(x1_temp - x1) <= tolerance && abs(x2_temp - x2) <= tolerance && abs(x3_temp - x3) <= tolerance) break;
        else if (iteration >= max_iterations) break;
        x1 = x1_temp;
        x2 = x2_temp;
        x3 = x3_temp;
        iteration++;
    } while (true);

    cout << "X1: " << x1 << endl;
    cout << "X2: " << x2 << endl;
    cout << "X3: " << x3 << endl;
}

void NumericalMethodsMidterm::gauss_seidel(double a[3][4], double x, double y, double z, int decimal_digits) {
    double x1 = x, x2 = y, x3 = z;
    int max_iterations = 1000;

    double tolerance;
    cout << "Tolerance: ";
    cin >> tolerance;

    for (int i = 0; i < 3; i++) {
        double highest = fabs(a[i][i]);
        int temp = i;
        for (int j = i + 1; j < 3; j++) {
            if (fabs(a[j][i] > fabs(highest))) {
                highest = a[j][i];
                temp = j;
            }
        }
        if (i != temp) {
            for (int j = 0; j < 4; j++) {
                swap(a[i][j], a[temp][j]);
            }
        }
    }

    cout << "Arranged equation:\n";
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 4; j++) {
            printf("%-10.*f", decimal_digits, a[i][j]);
        }
        cout << endl;
    }

    int iteration = 1;
    printf("%-10s | %-10s | %-10s | %-10s | %-10s | %-10s | %-10s\n",
        "Iteration", "x1", "x2", "x3", "Ex1", "Ex2", "Ex3");
    do {
        double temp1 = x1, temp2 = x2, temp3 = x3;
        x1 = (a[0][3] - ((a[0][1] * x2) + (a[0][2] * x3))) / a[0][0];
        x2 = (a[1][3] - ((a[1][0] * x1) + (a[1][2] * x3))) / a[1][1];
        x3 = (a[2][3] - ((a[2][0] * x1) + (a[2][1] * x2))) / a[2][2];

        printf("%-10d | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f | %-10.*f\n",
            iteration,
            decimal_digits, x1,
            decimal_digits, x2,
            decimal_digits, x3,
            decimal_digits, abs(temp1 - x1),
            decimal_digits, abs(temp2 - x2),
            decimal_digits, abs(temp3 - x3));

        if (abs(temp1 - x1) <= tolerance && abs(temp2 - x2) <= tolerance && abs(temp3 - x3) <= tolerance) break;
        else if (iteration >= max_iterations) break;
        iteration++;
    } while (true);

    cout << "X1: " << x1 << endl;
    cout << "X2: " << x2 << endl;
    cout << "X3: " << x3 << endl;
}

void NumericalMethodsFinals::linear_regression(int n, double x[100], double y[100]) {
    double m, b;
    double sum_x = 0, sum_y = 0, sum_xy = 0, sum_x_squared = 0;

    for (int i = 0; i < n; i++) {
        sum_x += x[i];
        sum_y += y[i];
        sum_xy += (x[i] * y[i]);
        sum_x_squared += (x[i] * x[i]);
    }

    m = ((n * sum_xy) - (sum_x * sum_y)) / ((n * sum_x_squared) - (sum_x * sum_x));
    b = (sum_y / n) - (m * (sum_x / n));

    printf("f(x): %.4f %c %.4fx", b, (m > 0) ? '+' : '-', m);

    double st = 0, sr = 0;
    for (int i = 0; i < n; i++) {
        double y_mean = sum_y / n;
        double y_actual = (m * x[i]) + b;
        st += (y_mean - y[i]) * (y_mean - y[i]);
        sr += (y_actual - y[i]) * (y_actual - y[i]);
    }

    cout << "\nCorrelation Coefficient: ";
    double r2 = (st - sr) / st;
    printf("%.4f", sqrt(r2));

    int choice;
    cout << "\n[1] Find x";
    cout << "\n[2] Find y";
    cout << "\n[3] Exit";
    cout << "\nChoose: ";
    cin >> choice;

    switch(choice) {
        case 1: {
            double y;
            cout << "y: ";
            cin >> y;
            printf("x: %.4f", (y - b) / m);
            break;
        }
        case 2: {
            double x;
            cout << "x: ";
            cin >> x;
            printf("y: %.4f", (m * x) + b);
            break;
        }
        case 3:
            break;
        default:
            break;
    }
}

void NumericalMethodsFinals::quadratic_regression(int n, double x[100], double y[100]) {
    double mat[3][4];
    double sum_x = 0, sum_x2 = 0, sum_x3 = 0, sum_x4 = 0, sum_y = 0, sum_xy = 0, sum_x2y = 0;

    for (int i = 0; i < n; i++) {
        sum_x += x[i];
        sum_x2 += x[i] * x[i];
        sum_x3 += x[i] * x[i] * x[i];
        sum_x4 += x[i] * x[i] * x[i] * x[i];
        sum_y += y[i];
        sum_xy += x[i] * y[i];
        sum_x2y += x[i] * x[i] * y[i];
    }

    mat[0][0] = n;
    mat[0][1] = sum_x;
    mat[0][2] = sum_x2;
    mat[0][3] = sum_y;
    mat[1][0] = sum_x;
    mat[1][1] = sum_x2;
    mat[1][2] = sum_x3;
    mat[1][3] = sum_xy;
    mat[2][0] = sum_x2;
    mat[2][1] = sum_x3;
    mat[2][2] = sum_x4;
    mat[2][3] = sum_x2y;

    double A[3][3] = {
        { mat[0][0], mat[0][1], mat[0][2] },
        { mat[1][0], mat[1][1], mat[1][2] },
        { mat[2][0], mat[2][1], mat[2][2] }
    };
    double Ax[3][3] = {
        { mat[0][3], mat[0][1], mat[0][2] },
        { mat[1][3], mat[1][1], mat[1][2] },
        { mat[2][3], mat[2][1], mat[2][2] }
    };
    double Ay[3][3] = {
        { mat[0][0], mat[0][3], mat[0][2] },
        { mat[1][0], mat[1][3], mat[1][2] },
        { mat[2][0], mat[2][3], mat[2][2] }
    };
    double Az[3][3] = {
        { mat[0][0], mat[0][1], mat[0][3] },
        { mat[1][0], mat[1][1], mat[1][3] },
        { mat[2][0], mat[2][1], mat[2][3] }
    };

    double D = determinant(A);
    double Dx = determinant(Ax);
    double Dy = determinant(Ay);
    double Dz = determinant(Az);

    if (D == 0) {
        cout << "There are no solutions.";
        return;
    }

    double a = Dx / D;
    double b = Dy / D;
    double c = Dz / D;

    printf("f(x): %.4f %c %.4fx %c %.4fx^2", a, (b > 0) ? '+' : '-', fabs(b), (c > 0) ? '+' : '-', fabs(c));

    int choice;
    cout << "\n[1] Find x";
    cout << "\n[2] Find y";
    cout << "\n[3] Exit";
    cout << "\nChoose: ";
    cin >> choice;

    switch(choice) {
        case 1: {
            double d;
            cout << "y: ";
            cin >> d;
            printf("\nx: %.4f", (-b + sqrt(((b * b) - (4 * c * (a - d))))) / (2 * c));
            printf("\nx: %.4f", (-b - sqrt(((b * b) - (4 * c * (a - d))))) / (2 * c));
            break;
        }
        case 2: {
            double d;
            cout << "x: ";
            cin >> d;
            printf("y: %.4f", a + (b * d) + (c * d * d));
            break;
        }
        case 3:
            break;
        default:
            break;
    }
}

void NumericalMethodsFinals::lagrange_interpolation(int n, double x[100], double y[100], int order, double find_y) {
    int start = 0;
    if (order < n - 1) {
        for (int i = 0; i < n; i++) {
            if (find_y > x[i] && find_y < x[i+1]) {
                start = i - (order / 2);
                if (start < 0) start = 0;
                if (start > n - (order + 1)) start = n - (order + 1);
                break;
            }
        }
    }

    sort(x, y, n);

    double result = 0;
    for (int i = start; i < start + (order + 1); i++) {
        double num = 1;
        double denom = 1;
        int count_num = 0;
        int count_denom = 0;
        for (int j = start; j < start + (order + 1); j++) {
            if (count_num == order) break;
            else if (i != j) {
                num *= (find_y - x[j]);
                count_num++;
            }
        }
        for (int j = start; j < start + (order + 1); j++) {
            if (count_denom == order) break;
            else if (i != j) {
                denom *= (x[i] - x[j]);
                count_denom++;
            }
        }
        result += (num / denom) * y[i];
    }

    printf("f(%f) = %.5f", find_y, result);
}

void NumericalMethodsFinals::newton_interpolation(int n, double x[100], double y[100], int order, double find_y) {
    int start = 0;
    if (order < n - 1) {
        for (int i = 0; i < n; i++) {
            if (find_y > x[i] && find_y < x[i+1]) {
                start = i - (order / 2);
                if (start < 0) start = 0;
                if (start > n - (order + 1)) start = n - (order + 1);
                break;
            }
        }
    }

    sort(x, y, n);

    double finite[n][100];
    for (int i = start; i < start + (order + 1); i++) {
        finite[0][i] = y[i];
    }
    for (int i = 1; i <= order; i++) {
        for (int j = start; j < start + (order + 1) - i; j++) {
            finite[i][j] = (finite[i-1][j+1] - finite[i-1][j]) / (x[j+i] - x[j]);
        }
    }
    double result = finite[0][start];
    for (int i = 1; i <= order; i++) {
        double product = 1;
        for (int j = start; j < start + i; j++) {
            product *= (find_y - x[j]);
        }
        result += (product * finite[i][start]);
    }
    printf("f(%f) = %.4f", find_y, result);
}

void NumericalMethodsFinals::trapezoidal_rule(double a, double b, int n, int d) {
    double total_2 = 0;
    double h = (b - a) / n;
    cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\tTrapezoidal Rule\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*g%-20.*f1     %-20.*f\n", d, a, d, f(a), d, f(a));
    for (int i = 1; i < n; i++) {
        double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
        total_2 += (2 * rounded);
        printf("     %-18.*g%-20.*f2     %-20.*f\n", d, a+(i*h), d, rounded, d, 2 * rounded);
    }
    printf("     %-18.*g%-20.*f1     %-20.*f\n", d, b, d, f(b), d, f(b));
    cout << "----------------------------------------------------------------------\n";
    printf("Total: %.*f\n", d, f(a) + total_2 + f(b));
    printf("h = %g\n", h);
    printf("I = %.*f", d, (h / 2) * (f(a) + total_2 + f(b)));
}

void NumericalMethodsFinals::romberg_integration(double a, double b, int num, int d) {
	double R[100][100] = {0.0};
	for (int m = 0; m < num; m++) {
		for (int n = m+1; n <= num; n++) {
			double segments = pow(2, n-1);
			double h = (b - a) / segments;
			if (m == 0) {
				double two_fx = 0;
				for (int i = 1; i < segments; i++) {
					two_fx += (2 * f(a + (i * h)));
				}
				R[n][m] = round((h / 2) * (f(a) + two_fx + f(b)) * pow(10, d)) / pow(10, d);
			}
			else {
				double m1 = 1;
				for (int i = 0; i < m; i++)
					m1 *= 4;
				R[n][m] = round(((m1 * R[n][m-1] - R[n-1][m-1]) / (m1 - 1)) * pow(10, d)) / pow(10, d);
			}
		}
	}
	for (int i = 1; i <= num; i++) {
        for (int j = 0; j < num; j++) {
            if (R[i][j] != 0.0) printf("%-10.*g", ((int)log10(R[i][j]) + 1) + d, R[i][j]);
            else printf("%-10", "");
        }
        cout << endl;
	}
	printf("I = %.*f", d, R[num][num-1]);
}

void NumericalMethodsFinals::one_third_simpsons_rule(double a, double b, int n, int d) {
	double total_odd = 0, total_even = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\t1/3 Simpson's Pattern\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*f%-20.*f1     %-20.*f\n", d, a, d, f(a), d, f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 2 == 1) {
			total_odd += (4.0 * rounded);
			printf("     %-18.*f%-20.*f4     %-20.*f\n", d, a+(i*h), d, rounded, d, 4.0 * rounded);
		}
		else if (i % 2 == 0) {
			total_even += (2.0 * rounded);
			printf("     %-18.*f%-20.*f2     %-20.*f\n", d, a+(i*h), d, rounded, d, 2.0 * rounded);
		}
	}
	printf("     %-18.*f%-20.*f1     %-20.*f\n", d, b, d, f(b), d, f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, f(a) + total_odd + total_even + f(b));
	printf("h = %g\n", h);
    printf("I = %.*f", d, (h / 3.0) * (f(a) + total_odd + total_even + f(b)));
}

void NumericalMethodsFinals::three_eighth_simpsons_rule(double a, double b, int n, int d) {
	double total_three = 0, total_other = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\t3/8 Simpson's Pattern\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*g%-20.*g1     %-20.*g\n", (fabs(a) < 1) ? (int)log10(fabs(a)) + d : (int)log10(fabs(a)) + 1 + d, a, (fabs(f(a)) < 1) ? (int)log10(fabs(f(a))) + d : (int)log10(f(a)) + 1 + d, f(a), (fabs(f(a)) < 1) ? (int)log10(fabs(f(a))) + d : (int)log10(fabs(f(a))) + 1 + d, f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 3 == 0) {
			total_three += (2.0 * rounded);
			printf("     %-18.*g%-20.*g2     %-20.*g\n", (fabs(a+(i*h)) < 1) ? (int)log10(fabs(a+(i*h))) + d : (int)log10(fabs(a+(i*h))) + 1 + d, a+(i*h), (fabs(rounded) < 1) ? (int)log10(fabs(rounded)) + d : (int)log10(fabs(rounded)) + 1 + d, rounded, (fabs(2.0 * rounded) < 1) ? (int)log10(fabs(2.0 * rounded)) + d : (int)log10(fabs(2.0 * rounded)) + 1 + d, 2.0 * rounded);
		}
		else {
			total_other += (3.0 * rounded);
			printf("     %-18.*g%-20.*g3     %-20.*g\n", (fabs(a+(i*h)) < 1) ? (int)log10(fabs(a+(i*h))) + d : (int)log10(fabs(a+(i*h))) + 1 + d, a+(i*h), (fabs(rounded) < 1) ? (int)log10(fabs(rounded)) + d : (int)log10(fabs(rounded)) + 1 + d, rounded, (fabs(3.0 * rounded) < 1) ? (int)log10(fabs(3.0 * rounded)) + d : (int)log10(fabs(3.0 * rounded)) + 1 + d, 3.0 * rounded);
		}
	}
	printf("     %-18.*g%-20.*g1     %-20.*g\n", (fabs(b) < 1) ? (int)log10(fabs(b)) + d : (int)log10(fabs(b)) + 1 + d, b, (fabs(f(b)) < 1) ? (int)log10(fabs(f(b))) + d : (int)log10(f(b)) + 1 + d, f(b), (fabs(f(b)) < 1) ? (int)log10(fabs(f(b))) + d : (int)log10(fabs(f(b))) + 1 + d, f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, f(a) + total_other + total_three + f(b));
	printf("h = %g\n", h);
	printf("I = %.*f", d, (3.0*h / 8.0) * (f(a) + total_other + total_three + f(b)));
}

void NumericalMethodsFinals::booles_rule(double a, double b, int n, int d) {
	double total_four = 0, total_12 = 0, total_32 = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\tBoole's Rule\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*g%-20.*g7      %-20.*g\n", dd(a, d), a, dd(f(a), d), f(a), dd(7.0 * f(a), d), 7.0 * f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 4 == 0) {
			total_four += (14.0 * rounded);
			printf("     %-18.*g%-20.*g14     %-20.*g\n", dd(a+(i*h), d), a+(i*h), dd(rounded, d), rounded, dd(14.0 * rounded, d), 14.0 * rounded);
		}
		else if (i % 4 == 2) {
			total_12 += (12.0 * rounded);
			printf("     %-18.*g%-20.*g12     %-20.*g\n", dd(a+(i*h), d), a+(i*h), dd(rounded, d), rounded, dd(12.0 * rounded, d), 12.0 * rounded);
		}
		else {
			total_32 += (32.0 * rounded);
			printf("     %-18.*g%-20.*g32     %-20.*g\n", dd(a+(i*h), d), a+(i*h), dd(rounded, d), rounded, dd(32.0 * rounded, d), 32.0 * rounded);
		}
	}
	printf("     %-18.*g%-20.*g7      %-20.*g\n", dd(b, d), b, dd(f(b), d), f(b), dd(7.0 * f(b), d), 7.0 * f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, (7.0*f(a) + total_32 + total_four + total_12 + 7.0*f(b)));
	printf("h = %g\n", h);
	printf("I = %.*f", d, (2*h / 45) * (7.0*f(a) + total_32 + total_four + total_12 + 7.0*f(b)));
}

void NumericalMethodsFinals::trapezoidal_rule_plus_truncation_error(double a, double b, int n, int d) {
    double total_2 = 0;
    double h = (b - a) / n;
    cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\tTrapezoidal Rule\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*g%-20.*f1     %-20.*f\n", d, a, d, f(a), d, f(a));
    for (int i = 1; i < n; i++) {
        double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
        total_2 += (2 * rounded);
        printf("     %-18.*g%-20.*f2     %-20.*f\n", d, a+(i*h), d, rounded, d, 2 * rounded);
    }
    printf("     %-18.*g%-20.*f1     %-20.*f\n", d, b, d, f(b), d, f(b));
    cout << "----------------------------------------------------------------------\n";
    printf("Total: %.*f\n", d, f(a) + total_2 + f(b));
    printf("h = %g\n", h);
    double I = (h / 2) * (f(a) + total_2 + f(b));
    printf("I = %.*f\n", d, I);
    
    double f_bar = round((df(b) - df(a)) / (b - a) * pow(10, d)) / pow(10, d);
    double Ea = (-1 * pow(b - a, 3) / (12.0 * pow(n, 2))) * f_bar;
    printf("Truncation Error = %.*g\n", ((fabs(Ea) < 1)) ? (int)log10(fabs(Ea)) + d : (int)log10(fabs(Ea)) + 1 + d, Ea);
    printf("I (actual) = %.*g", (fabs(I + Ea) < 1) ? (int)log10(fabs(I + Ea)) + d : (int)log10(fabs(I + Ea)) + 1 + d, I + Ea);
}

void NumericalMethodsFinals::one_third_simpsons_plus_truncation_error(double a, double b, int n, int d) {
	double total_odd = 0, total_even = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\t1/3 Simpson's Pattern\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*f%-20.*f1     %-20.*f\n", d, a, d, f(a), d, f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 2 == 1) {
			total_odd += (4.0 * rounded);
			printf("     %-18.*f%-20.*f4     %-20.*f\n", d, a+(i*h), d, rounded, d, 4.0 * rounded);
		}
		else if (i % 2 == 0) {
			total_even += (2.0 * rounded);
			printf("     %-18.*f%-20.*f2     %-20.*f\n", d, a+(i*h), d, rounded, d, 2.0 * rounded);
		}
	}
	printf("     %-18.*f%-20.*f1     %-20.*f\n", d, b, d, f(b), d, f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, f(a) + total_odd + total_even + f(b));
	printf("h = %g\n", h);
    double I = (h / 3.0) * (f(a) + total_odd + total_even + f(b));
    printf("I = %.*f\n", d, I);

    double eps = 0.01;
    double f_bar = round(((((f(b + (2.0 * eps)) - (2.0 * f(b + eps)) + (2.0 * f(b - eps)) - f(b - (2.0 * eps))) / (2.0 * pow(eps, 3)))
                        - ((f(a + (2.0 * eps)) - (2.0 * f(a + eps)) + (2.0 * f(a - eps)) - f(a - (2.0 * eps))) / (2.0 * pow(eps, 3)))) 
                        / (b - a)) * pow(10, d)) / pow(10, d);
    double Ea = (-1 * pow(b - a, 5) / (180 * pow(n, 4))) * f_bar;
    printf("Truncation Error = %.*g\n", ((fabs(Ea) < 1)) ? (int)log10(fabs(Ea)) + d : (int)log10(fabs(Ea)) + 1 + d, Ea);
    printf("I (actual) = %.*g", (fabs(I + Ea) < 1) ? (int)log10(fabs(I + Ea)) + d : (int)log10(fabs(I + Ea)) + 1 + d, I + Ea);
}

void NumericalMethodsFinals::three_eighth_simpsons_plus_truncation_error(double a, double b, int n, int d) {
	double total_three = 0, total_other = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\t3/8 Simpson's Pattern\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*f%-20.*f1     %-20.*f\n", d, a, d, f(a), d, f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 3 == 0) {
			total_three += (2.0 * rounded);
			printf("     %-18.*f%-20.*f2     %-20.*f\n", d, a+(i*h), d, rounded, d, 2.0 * rounded);
		}
		else {
			total_other += (3.0 * rounded);
			printf("     %-18.*f%-20.*f3     %-20.*f\n", d, a+(i*h), d, rounded, d, 3.0 * rounded);
		}
	}
	printf("     %-18.*f%-20.*f1     %-20.*f\n", d, b, d, f(b), d, f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, f(a) + total_other + total_three + f(b));
	printf("h = %g\n", h);
    double I = (3.0*h / 8.0) * (f(a) + total_other + total_three + f(b));
	printf("I = %.*f\n", d, I);

    double eps = 0.01;
    double f_bar = round(((((f(b + (2.0 * eps)) - (2.0 * f(b + eps)) + (2.0 * f(b - eps)) - f(b - (2.0 * eps))) / (2.0 * pow(eps, 3)))
                        - ((f(a + (2.0 * eps)) - (2.0 * f(a + eps)) + (2.0 * f(a - eps)) - f(a - (2.0 * eps))) / (2.0 * pow(eps, 3)))) 
                        / (b - a)) * pow(10, d)) / pow(10, d);
    double Ea = (-1 * pow(b - a, 5) / (80 * pow(n, 4))) * f_bar;
    printf("Truncation Error = %.*g\n", ((fabs(Ea) < 1)) ? (int)log10(fabs(Ea)) + d : (int)log10(fabs(Ea)) + 1 + d, Ea);
    printf("I (actual) = %.*g", (fabs(I + Ea) < 1) ? (int)log10(fabs(I + Ea)) + d : (int)log10(fabs(I + Ea)) + 1 + d, I + Ea);
}

void NumericalMethodsFinals::booles_rule_plus_truncation_error(double a, double b, int n, int d) {
	double total_four = 0, total_12 = 0, total_32 = 0;
	double h = (b - a) / n;
	cout << "----------------------------------------------------------------------\n";
    cout << "\tx\t\tf(x)\t\tBoole's Rule\n";
    cout << "----------------------------------------------------------------------\n";
    printf("     %-18.*g%-20.*f7      %-20.*f\n", d, a, d, f(a), d, 7.0 * f(a));
	for (int i = 1; i < n; i++) {
		double rounded = round(f(a + i * h) * pow(10.0, d)) / pow(10.0, d);
		if (i % 4 == 0) {
			total_four += (14.0 * rounded);
			printf("     %-18.*g%-20.*g14     %-20.*f\n", d, a+(i*h), d, rounded, d, 14.0 * rounded);
		}
		else if (i % 4 == 2) {
			total_12 += (12.0 * rounded);
			printf("     %-18.*g%-20.*g12     %-20.*f\n", d, a+(i*h), d, rounded, d, 12.0 * rounded);
		}
		else {
			total_32 += (32.0 * rounded);
			printf("     %-18.*g%-20.*g32     %-20.*f\n", d, a+(i*h), d, rounded, d, 32.0 * rounded);
		}
	}
	printf("     %-18.*g%-20.*g7      %-20.*f\n", d, b, d, f(b), d, 7.0 * f(b));
    cout << "----------------------------------------------------------------------\n";
	printf("Total: %.*f\n", d, (7.0*f(a) + total_32 + total_four + total_12 + 7.0*f(b)));
	printf("h = %g\n", h);
    double I =  (2*h / 45) * (7.0*f(a) + total_32 + total_four + total_12 + 7.0*f(b));
	printf("I = %.*f\n", d, I);

    double eps = 0.01;
    double fifth_derivative_b = (f(b + (3.0 * eps)) - (4.0 * f(b + (2.0 * eps))) + (5.0 * f(b + eps)) - (5.0 * f(b - eps)) + (4.0 * f(b - (2.0 * eps))) - f(b - (3.0 * eps)));
    double fifth_derivative_a = (f(a + (3.0 * eps)) - (4.0 * f(a + (2.0 * eps))) + (5.0 * f(a + eps)) - (5.0 * f(a - eps)) + (4.0 * f(a - (2.0 * eps))) - f(a - (3.0 * eps)));
    double f_bar = round(((fifth_derivative_b - fifth_derivative_a) / (b - a)) * pow(10, d)) / pow(10, d);
    double Ea = ((-8.0 / 945) * pow(b - a, 7) / pow(n, 6)) * f_bar;
    printf("Truncation Error = %.*g\n", ((fabs(Ea) < 1)) ? (int)log10(fabs(Ea)) + d : (int)log10(fabs(Ea)) + 1 + d, Ea);
    printf("I (actual) = %.*g", (fabs(I + Ea) < 1) ? (int)log10(fabs(I + Ea)) + d : (int)log10(fabs(I + Ea)) + 1 + d, I + Ea);
}

void NumericalMethodsFinals::forward_divided_difference(double x, double h1, double h2, int d) {
    double dft_h1 = (f(x + h1) - f(x)) / h1;
    double dft_h2 = (f(x + h2) - f(x)) / h2;
    double dfa_h1 = ((-1.0 * f(x + (2.0 * h1))) + (4.0 * f(x + h1)) - (3.0 * f(x))) / (2.0 * h1);
    double dfa_h2 = ((-1.0 * f(x + (2.0 * h2))) + (4.0 * f(x + h2)) - (3.0 * f(x))) / (2.0 * h2);
    printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);
}

void NumericalMethodsFinals::fdd_plus_richardson_extrapolation(double x, double h1, double h2, int d) {
    double dft_h1 = round(((f(x + h1) - f(x)) / h1) * pow(10, d)) / pow(10, d);
    double dft_h2 = round(((f(x + h2) - f(x)) / h2) * pow(10, d)) / pow(10, d);
    double dfa_h1 = ((-1.0 * f(x + (2.0 * h1))) + (4.0 * f(x + h1)) - (3.0 * f(x))) / (2.0 * h1);
    double dfa_h2 = ((-1.0 * f(x + (2.0 * h2))) + (4.0 * f(x + h2)) - (3.0 * f(x))) / (2.0 * h2);
    printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);
    
    double richardson = dft_h2 + ((1.0 / 3.0) * (dft_h2 - dft_h1));
    printf("f'(x) [richardson extrapolation] = %.*g\n", (fabs(richardson) < 1) ? (int)log10(fabs(richardson)) + d : (int)log10(fabs(richardson)) + 1 + d, richardson);
}

void NumericalMethodsFinals::backward_divided_difference(double x, double h1, double h2, int d) {
    double dft_h1 = (f(x) - f(x - h1)) / h1;
    double dft_h2 = (f(x) - f(x - h2)) / h2;
    double dfa_h1 = ((3.0 * f(x)) - (4.0 * f(x - h1)) + f(x - (2.0 * h1))) / (2.0 * h1);
    double dfa_h2 = ((3.0 * f(x)) - (4.0 * f(x - h2)) + f(x - (2.0 * h2))) / (2.0 * h2);
    printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);
}

void NumericalMethodsFinals::bdd_plus_richardson_extrapolation(double x, double h1, double h2, int d) {
    double dft_h1 = round(((f(x) - f(x - h1)) / h1) * pow(10, d)) / pow(10, d);
    double dft_h2 = round(((f(x) - f(x - h2)) / h2) * pow(10, d)) / pow(10, d);
    double dfa_h1 = ((3.0 * f(x)) - (4.0 * f(x - h1)) + f(x - (2.0 * h1))) / (2.0 * h1);
    double dfa_h2 = ((3.0 * f(x)) - (4.0 * f(x - h2)) + f(x - (2.0 * h2))) / (2.0 * h2);
    printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);

    double richardson = dft_h2 + ((1.0 / 3.0) * (dft_h2 - dft_h1));
    printf("f'(x) [richardson extrapolation] = %.*g\n", (fabs(richardson) < 1) ? (int)log10(fabs(richardson)) + d : (int)log10(fabs(richardson)) + 1 + d, richardson);
}

void NumericalMethodsFinals::central_divided_difference(double x, double h1, double h2, int d) {
	double dft_h1 = (f(x + h1) - f(x - h1)) / (2.0 * h1);
	double dft_h2 = (f(x + h2) - f(x - h2)) / (2.0 * h2);
    double dfa_h1 = (-1 * f(x + 2.0 * h1) + 8.0 * f(x + h1) - 8.0 * f(x - h1) + f(x - 2.0 * h1)) / (12.0 * h1);
    double dfa_h2 = (-1 * f(x + 2.0 * h2) + 8.0 * f(x + h2) - 8.0 * f(x - h2) + f(x - 2.0 * h2)) / (12.0 * h2);
	printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);
}

void NumericalMethodsFinals::cdd_plus_richardson_extrapolation(double x, double h1, double h2, int d) {
	double dft_h1 = round(((f(x + h1) - f(x - h1)) / (2.0 * h1)) * pow(10, d)) / pow(10, d);
	double dft_h2 = round((f(x + h2) - f(x - h2)) / (2.0 * h2) * pow(10, d)) / pow(10, d);
    double dfa_h1 = (-1 * f(x + 2.0 * h1) + 8.0 * f(x + h1) - 8.0 * f(x - h1) + f(x - 2.0 * h1)) / (12.0 * h1);
    double dfa_h2 = (-1 * f(x + 2.0 * h2) + 8.0 * f(x + h2) - 8.0 * f(x - h2) + f(x - 2.0 * h2)) / (12.0 * h2);
	printf("f'(x) [truncated at h1] = %.*g\n", (fabs(dft_h1) < 1) ? (int)log10(fabs(dft_h1)) + d : (int)log10(fabs(dft_h1)) + 1 + d, dft_h1);
    printf("f'(x) [truncated at h2] = %.*g\n", (fabs(dft_h2) < 1) ? (int)log10(fabs(dft_h2)) + d : (int)log10(fabs(dft_h2)) + 1 + d, dft_h2);
    printf("f'(x) [accurate at h1] = %.*g\n", (fabs(dfa_h1) < 1) ? (int)log10(fabs(dfa_h1)) + d : (int)log10(fabs(dfa_h1)) + 1 + d, dfa_h1);
    printf("f'(x) [accurate at h2] = %.*g\n", (fabs(dfa_h2) < 1) ? (int)log10(fabs(dfa_h2)) + d : (int)log10(fabs(dfa_h2)) + 1 + d, dfa_h2);

    double richardson = dft_h2 + ((1.0 / 3.0) * (dft_h2 - dft_h1));
    printf("f'(x) [richardson extrapolation] = %.*g\n", (fabs(richardson) < 1) ? (int)log10(fabs(richardson)) + d : (int)log10(fabs(richardson)) + 1 + d, richardson);
}

double NumericalMethodsMidterm::f(double x) {
    if (equation_choice == '1') {
        double result = 0;
        for (int i = terms; i >= 0; i--) {
            double temp = coefficients[i];
            for (int j = 0; j < i; j++) {
                temp *= x;
            }
            result += temp;
        }
        return result;
    }
    else if (equation_choice == '3') {
        // change this anytime
        constexpr double PI = 3.14159265358979323846;
        return (1.0 / sqrt(2.0 * PI)) * (exp(-(x * x / 2.0)));
    }
    return 0.0;
}

double NumericalMethodsMidterm::df(double x) {
    double h = cbrt(numeric_limits<double>::epsilon());
    return (f(x + h) - f(x - h)) / (2.0 * h);
}

double NumericalMethodsFinals::determinant(double m[3][3]) {
    return (m[0][0] * ((m[1][1] * m[2][2]) - (m[1][2] * m[2][1])))
         - (m[0][1] * ((m[1][0] * m[2][2]) - (m[1][2] * m[2][0])))
         + (m[0][2] * ((m[1][0] * m[2][1]) - (m[1][1] * m[2][0])));
}

void NumericalMethodsFinals::sort(double* x, double* y, int size) {
    for (int i = 0; i < size; i++) {
        for (int j = i + 1; j < size; j++) {
            if (x[i] > x[j]) {
                char tempx = x[i];
                x[i] = x[j];
                x[j] = tempx;
                char tempy = y[i];
                y[i] = y[j];
                y[j] = tempy;
            }
        }
    }
}

int NumericalMethodsFinals::dd(double x, int d) {
    if (fabs(x) < 1) return (int)log10(fabs(x)) + d;
    else return (int)log10(fabs(x)) + 1 + d;
    return 0;
}

void NumericalMethodsMidterm::createEquation(char choice) {
    if (choice == '1') {
        cout << "Terms (highest n: x^n): ";
        cin >> terms;

        cout << "Coefficients:\n";
        for (int i = terms; i >= 0; i--) {
            cin >> coefficients[i];
        }

        cout << "\nPolynomial:\n";
        for (int i = terms; i >= 0; i--) {
            if ((fabs(coefficients[i]) > 0.0 && fabs(coefficients[i]) != 1.0) || (i == 0 && coefficients[i] != 0.0)) printf("%g", fabs(coefficients[i]));
            if (i != 0 && coefficients[i] != 0.0) cout << "x";
            if (i > 1 && coefficients[i] != 0.0) cout << "^" << i;
            if (i > 0) {
                if (coefficients[i - 1] > 0.0) cout << " + ";
                else if (coefficients[i - 1] < 0.0) cout << " - ";
            }
        }
        cout << endl << endl;
    }
}

void NumericalMethodsMidterm::chooseEquation() {
    cout << "\n[1] Polynomial\n";
    cout << "[2] Transcedental\n";
    cout << "[3] Custom Equation\n";
    cout << "Choose: ";
    cin >> equation_choice;

    createEquation(equation_choice);
}

int main() {
    NumericalMethodsMidterm nmm;
    NumericalMethodsFinals nmf(nmm);

    cout << "=========================== Root Finding ===========================\n";
    cout << "[1] Bisection\n";
    cout << "[2] Regula Falsi\n";
    cout << "[3] Method of Simultaneous Substitution (beta)\n";
    cout << "[4] Secant Method\n";
    cout << "[5] Newton / Newton Raphson\n";
    cout << "[6] Muller's\n";
    cout << "[7] Bairstow's\n";
    cout << "=========================== Matrix Decomposition ===========================\n";
    cout << "[8] Cholesky's Method\n";
    cout << "[9] Crout's Method\n";
    cout << "[10] Doolittle's Method\n";
    cout << "=========================== Linear Equations ===========================\n";
    cout << "[11] Gauss-Jacobi\n";
    cout << "[12] Gauss-Seidel\n";
    cout << "=========================== Curve Fitting & Interpolation ===========================\n";
    cout << "[13] Linear Regression\n";
    cout << "[14] Quadratic Regression\n";
    cout << "[15] Lagrange Interpolation\n";
    cout << "[16] Newton's Divided Difference Interpolation\n";
    cout << "=========================== Numerical Integration ===========================\n";
    cout << "[17] Trapezoidal Rule\n";
    cout << "[18] Romberg Integration\n";
    cout << "[19] 1/3 Simpson's Rule\n";
    cout << "[20] 3/8 Simpson's Rule\n";
    cout << "[21] Boole's Rule\n";
    cout << "[22] Trapezoidal Rule + Truncation Error\n";
    cout << "[23] 1/3 Simpson's Rule + Truncation Error\n";
    cout << "[24] 3/8 Simpson's Rule + Truncation Error\n";
    cout << "[25] Boole's Rule + Truncation Error\n";
    cout << "=========================== Numerical Differentiation ===========================\n";
    cout << "[26] Forward Divided Difference\n";
    cout << "[27] Forward Divided Difference + Richardson Extrapolation\n";
    cout << "[28] Backward Divided Difference\n";
    cout << "[29] Backward Divided Difference + Richardson Extrapolation\n";
    cout << "[30] Central Divided Difference\n";
    cout << "[31] Central Divided Difference + Richardson Extrapolation\n";
    cout << "Choose a topic: ";
    int topic;
    cin >> topic;

    double matrix[3][4];
    if (topic >= 8 && topic <= 12) {
        cout << "\na11x + a12y + a13z = c1\n";
        cout << "a21x + a22y + a13z = c2\n";
        cout << "a31x + a22y + a13z = c3\n";
        cout << "Inputs for a(n) and c(n):\n";
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 4; j++) {
                cin >> matrix[i][j];
            }
        }
    }

    double x1, x2, x3;
    if (topic == 11 || topic == 12) {
        cout << "Initial Guess (x1): ";
        cin >> x1;
        cout << "Initial Guess (x2): ";
        cin >> x2;
        cout << "Initial Guess (x3): ";
        cin >> x3;
    }

    int decimal_digits;
    cout << "How many decimal digits?: ";
    cin >> decimal_digits;

    switch(topic) {
        case 1: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.bisection(initial_guess, decimal_digits);
            break;
        }
        case 2: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.regula_falsi(initial_guess, decimal_digits);
            break;
        }
        case 3: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.MOSS(initial_guess, decimal_digits);
            break;
        }
        case 4: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.secant(initial_guess, decimal_digits);
            break;
        }
        case 5: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.newton_raphson(initial_guess, decimal_digits);
            break;
        }
        case 6: {
            nmm.chooseEquation();

            double initial_guess;
            cout << "Initial Guess: ";
       	 cin >> initial_guess;
            nmm.muller(initial_guess, decimal_digits);
            break;
        }
        case 7: {
            nmm.createEquation('1');
            double r, s;
            cout << "Initial Guess [r]: ";
            cin >> r;
            cout << "Initial Guess [s]: ";
            cin >> s;
            nmm.bairstow(r, s, decimal_digits);
            break;
        }
        case 8: {
            nmm.cholesky(matrix, decimal_digits);
            break;
        }
        case 9: {
            nmm.crout(matrix, decimal_digits);
            break;
        }
        case 10: {
            nmm.doolittle(matrix, decimal_digits);
            break;
        }
        case 11: {
            nmm.gauss_jacobi(matrix, x1, x2, x3, decimal_digits);
            break;
        }
        case 12: {
            nmm.gauss_seidel(matrix, x1, x2, x3, decimal_digits);
            break;
        }
        case 13: {
            int values;
            cout << "How many values?: ";
            cin >> values;

            double x[values], y[values];
            cout << "x: ";
            for (int i = 0; i < values; i++) cin >> x[i];
            cout << "y: ";
            for (int i = 0; i < values; i++) cin >> y[i];

            nmf.linear_regression(values, x, y);
            break;
        }
        case 14: {
            int values;
            cout << "How many values?: ";
            cin >> values;

            double x[values], y[values];
            cout << "x: ";
            for (int i = 0; i < values; i++) cin >> x[i];
            cout << "y: ";
            for (int i = 0; i < values; i++) cin >> y[i];

            nmf.quadratic_regression(values, x, y);
            break;
        }
        case 15: {
            int values;
            cout << "How many values?: ";
            cin >> values;

            double x[values], y[values];
            cout << "x: ";
            for (int i = 0; i < values; i++) cin >> x[i];
            cout << "y: ";
            for (int i = 0; i < values; i++) cin >> y[i];

            int order;
            cout << "Order [Recommended = " << values - 1 << "]: ";
            cin >> order;

            double find_y;
            cout << "Find y for x = ";
            cin >> find_y;

            nmf.lagrange_interpolation(values, x, y, order, find_y);
            break;
        }
        case 16: {
            int values;
            cout << "How many values?: ";
            cin >> values;

            double x[values], y[values];
            cout << "x: ";
            for (int i = 0; i < values; i++) cin >> x[i];
            cout << "y: ";
            for (int i = 0; i < values; i++) cin >> y[i];

            int order;
            cout << "Order [Recommended = " << values - 1 << "]: ";
            cin >> order;

            double find_y;
            cout << "Find y for x = ";
            cin >> find_y;

            nmf.newton_interpolation(values, x, y, order, find_y);
            break;
        }
        case 17: {
            nmm.chooseEquation();

            double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	cout << "n: ";
        	cin >> n;

        	nmf.trapezoidal_rule(a, b, n, decimal_digits);
        	break;
        }
        case 18: {
        	nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "a: ";
        	cin >> a;
        	cout << "b: ";
        	cin >> b;
        	cout << "size of romberg [n*n]: ";
        	cin >> n;

        	nmf.romberg_integration(a, b, n, decimal_digits);
        	break;
        }
        case 19: {
        	nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 2 != 0);

        	nmf.one_third_simpsons_rule(a, b, n, decimal_digits);
  	        break;
        }
        case 20: {
        	nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 3 != 0);

        	nmf.three_eighth_simpsons_rule(a, b, n, decimal_digits);
        	break;
        }
        case 21: {
        	nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 4 != 0);

        	nmf.booles_rule(a, b, n, decimal_digits);
        	break;
        }
        case 22: {
            nmm.chooseEquation();

            double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	cout << "n: ";
        	cin >> n;

        	nmf.trapezoidal_rule_plus_truncation_error(a, b, n, decimal_digits);
        	break;
        }
        case 23: {
            nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 2 != 0);

        	nmf.one_third_simpsons_plus_truncation_error(a, b, n, decimal_digits);
  	        break;
        }
        case 24: {
            nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 3 != 0);

        	nmf.three_eighth_simpsons_plus_truncation_error(a, b, n, decimal_digits);
        	break;
        }
        case 25: {
            nmm.chooseEquation();

        	double a, b;
        	int n;
        	cout << "Lower Limit: ";
        	cin >> a;
        	cout << "Upper Limit: ";
        	cin >> b;
        	do {
        		cout << "n: ";
        		cin >> n;
        	} while (n % 4 != 0);

        	nmf.booles_rule_plus_truncation_error(a, b, n, decimal_digits);
        	break;
        }
        case 26: {
            nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.forward_divided_difference(x, h1, h2, decimal_digits);
        	break;
        }
        case 27: {
            nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.fdd_plus_richardson_extrapolation(x, h1, h2, decimal_digits);
        	break;
        }
        case 28: {
            nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.backward_divided_difference(x, h1, h2, decimal_digits);
            break;
        }
        case 29: {
            nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.bdd_plus_richardson_extrapolation(x, h1, h2, decimal_digits);
            break;
        }
        case 30: {
            nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.central_divided_difference(x, h1, h2, decimal_digits);
        	break;
        }
        case 31: {
        	nmm.chooseEquation();

        	double x, h1;
        	cout << "x: ";
        	cin >> x;
        	cout << "h: ";
        	cin >> h1;
            double h2 = h1 / 2.0;

        	nmf.cdd_plus_richardson_extrapolation(x, h1, h2, decimal_digits);
        	break;
        }
        default:
            break;
    }

    return 0;
}
