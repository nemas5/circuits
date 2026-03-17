#include <iostream>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <cmath>
#include <vector>
#include <functional>
#include <fstream>
#include <algorithm>

using namespace std;

class Element {
    protected:
        int left;
        int right;
        char type;
        double value;
        int e_ist_number = 0;
        double mft = 0.026;
    public:
        Element(int a, int b, char c, double d, int e = 0, double f = 0)
            : left(a), right(b), type(c), value(d), e_ist_number(e), mft(f) {}
        int get_left() const {return left;}
        int get_right() const {return right;}
        char get_type() const {return type;}
        double get_value() const {return value;}
        int get_e() const {return e_ist_number;}
        double get_mft() const {return mft;}
};

void formVector(const vector<Element>& elements, const vector<double> base, vector<double>& result,
                int points, const vector<double> base_prev, double delta_t) {
    double contr;
    int ind;
    double val;
    const double e = 2.718281828459045;
    fill(result.begin(), result.end(), 0.);

    for (int i = 0; i < elements.size(); i++) {
        const Element& el = elements[i];
        if (el.get_type() == 'R' || el.get_type() == 'C' || el.get_type() == 'L') {
            if (el.get_type() == 'R') {
                ind = points * 2 - 1;
                val = 1. / el.get_value();
            }
            else if (el.get_type() == 'C') {
                ind = 0 - 1;
                val = el.get_value();
            }
            else {
                ind = points - 1;
                val = 1. / el.get_value();
            }

            if (el.get_left() == 0)
                contr = val * (base[el.get_right() + ind]);
            else if (el.get_right() == 0)
                contr = val * (base[el.get_left() + ind]);
            else
                contr = val * (base[el.get_left() + ind] - base[el.get_right() + ind]);
        }
        else if (el.get_type() == 'I') {
            contr = el.get_value();
        }
        else if (el.get_type() == 'D') {
            ind = points * 2 - 1;
            contr = el.get_value() * (pow(e, (base[el.get_left() + ind] - base[el.get_right() + ind]) / el.get_mft()) - 1.);
        }
        else {
            ind = points * 3 - 1;
            contr = base[el.get_e() + ind];
            result[ind + el.get_e()] = el.get_value() - (base[el.get_left() + ind - points] - base[el.get_right() + ind - points]);
        }

        ind = points * 2 - 1;
        if (el.get_left() != 0)
            result[ind + el.get_left()] += contr;
        if (el.get_right() != 0)
            result[ind + el.get_right()] -= contr;
    }

    ind = points * 2;
    for (int i = 0; i < points; i++) {
        result[i] = base[i] - (base[i + ind] - base_prev[i + ind]) / delta_t;
    }

    ind = points;
    for (int i = points; i < points * 2; i++) {
        result[i] = base[i] - (base_prev[i] + base[i + ind] * delta_t);
    }

    for (int i = 0; i < result.size(); i++)
        result[i] *= -1.;
}

void formMatrix(const vector<Element>& elements, vector<vector<double>>& result,
                int points, double delta_t, const vector<double>& base) {
    for (int i = 0; i < result.size(); i++)
        fill(result[i].begin(), result[i].end(), 0.);
    int ind_y;
    int ind_x;
    const double e = 2.718281828459045;

    for (int i = 0; i < points * 2; i++) {
        result[i][i] = 1.;
        if (i < points)
            result[i][points * 2 + i] = -1. / delta_t;
        else
            result[i][points + i] = -1. * delta_t;
    }
    
    for (int i = 0; i < elements.size(); i++) {
        const Element& el = elements[i];
        double val;
        if (el.get_type() == 'R' || el.get_type() == 'C' || el.get_type() == 'L' || el.get_type() == 'D') {
            ind_y = points * 2 - 1;
            if (el.get_type() == 'R') {
                ind_x = points * 2 - 1;
                val = 1. / el.get_value();
            }
            else if (el.get_type() == 'C') {
                ind_x = 0 - 1;
                val = el.get_value();
            }
            else if (el.get_type() == 'L') {
                ind_x = points - 1;
                val = 1. / el.get_value();
            }
            else if (el.get_type() == 'D') {
                ind_x = points * 2 - 1;
                val = el.get_value() / el.get_mft() * pow(e, (base[ind_y + el.get_left()] - base[ind_y + el.get_right()]) / el.get_mft());
            }
            
            if (el.get_left() == 0)
                result[ind_y + el.get_right()][ind_x + el.get_right()] -= val;
            else if (el.get_right() == 0)
                result[ind_y + el.get_left()][ind_x + el.get_left()] += val;
            else {
                result[ind_y + el.get_left()][ind_x + el.get_left()] += val;
                result[ind_y + el.get_left()][ind_x + el.get_right()] -= val;
                result[ind_y + el.get_right()][ind_x + el.get_left()] -= val;
                result[ind_y + el.get_right()][ind_x + el.get_right()] += val;
            }
        }
        else if (el.get_type() == 'E') {
            ind_x = points * 2 - 1;
            ind_y = points * 3 - 1;
            result[ind_y + el.get_e()][ind_x + el.get_e() + el.get_left() - 1] -= 1.;
            result[ind_y + el.get_e()][ind_x + el.get_e() + el.get_right() - 1] += 1.;
            ind_x = points * 3 - 1;
            ind_y = points * 2 - 1;
            result[ind_y + el.get_e() + el.get_left() - 1][ind_x + el.get_e()] += 1.;
            result[ind_y + el.get_e() + el.get_right() - 1][ind_x + el.get_e()] -= 1.;
        }
    }

}

void solve_slau(vector<vector<double>> a, vector<double> b, vector<double>& result) {
    int n = a.size();

    for (int i = 0; i < n; i++) {
        int maxRow = i;
        for (int k = i + 1; k < n; k++) {
            if (fabs(a[k][i]) > fabs(a[maxRow][i])) {
                maxRow = k;
            }
        }
        swap(a[i], a[maxRow]);
        swap(b[i], b[maxRow]);

        for (int j = i + 1; j < n; j++) {
            double factor = a[j][i] / a[i][i];
            for (int k = i; k < n; k++) {
                a[j][k] -= factor * a[i][k];
            }
            b[j] -= factor * b[i];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        double sum = b[i];
        for (int j = i + 1; j < n; j++) {
            sum -= a[i][j] * result[j];
        }
        result[i] = sum / a[i][i];
    }
}

int main() {
    ofstream file_out("file.txt");

    vector<Element> elements;

    int points = 5;
    int e_ist = 1;

    double I1 = 1.;
    elements.emplace_back(0, 1, 'I', I1);

    double It = 1e-12;
    double Mft = 0.026;
    elements.emplace_back(3, 4, 'D', It, 0, Mft);

    double L = 0.001;
    elements.emplace_back(1, 0, 'L', L);

    double C1 = 0.001;
    elements.emplace_back(2, 0, 'L', C1);

    double C2 = 0.01e-6;
    elements.emplace_back(5, 0, 'C', C2);

    double C3 = 2e-12;
    elements.emplace_back(3, 4, 'C', C3);

    double R1 = 10.;
    elements.emplace_back(1, 2, 'R', R1);

    double R2 = 1000.;
    elements.emplace_back(5, 0, 'R', R2);

    double R3 = 20.;
    elements.emplace_back(2, 3, 'R', R3);

    double R4 = 1e6;
    elements.emplace_back(3, 4, 'R', R4);

    double E = 100.;
    elements.emplace_back(4, 5, 'E', E, 1);

    int mm_size = 3 * points + e_ist;
    vector<double> base(mm_size, 0); // начальное приближение
    vector<double> base_prev(mm_size); // начальные условия
    vector<double> base_prev_prev(mm_size);
    base_prev = base;
    base_prev_prev = base;
    vector<double> base_delta(mm_size, 0);

    vector<vector<double>> matrix(mm_size, vector<double>(mm_size, 0));
    vector<double> vec(mm_size, 0);

    double delta_t = 1e-15;
    double delta_t_prev = delta_t;
    double const smn = 1e-20;

    double delta;
    double delta_cur;
    double const delta1 = 1e-2;
    double const delta2 = 1e-4;

    double const tm_end = 1e-3;
    double tm_cur = 0.;

    int n = 0;
    double const acr = 1e-3;

    int flag;
    int step = 0;
    int newton_attempts = 0;
    int euler_attempts = 0;

    while (tm_cur < tm_end) {
        euler_attempts++;
        flag = 1;
        n = 0;
        while (flag) { // Newton
            n++;
            newton_attempts++;
            formMatrix(elements, matrix, points, delta_t, base);
            formVector(elements, base, vec, points, base_prev, delta_t);
            solve_slau(matrix, vec, base_delta);

            if (*max_element(base_delta.begin(), base_delta.end(), [](int a, int b) {return abs(a) < abs(b);}) <= acr)
                flag = 0;

            for (int i = 0; i < mm_size; i++)
                base[i] += base_delta[i];
            
            if (n > 7 && flag == 1) {
                n = 0;
                delta_t /= 2.;
                if (delta_t < smn) {
                    cout << "Bad in Newton" << endl;
                    return 1;
                }
                base = base_prev;
            }
        }

        delta = 0.;
        for (int i = points; i < 3 * points - 1; i++) {
            delta_cur = 0.5 * fabs((base[i] - 2 * base_prev[i] + base_prev_prev[i]) / (delta_t * delta_t_prev)) * delta_t * delta_t;
            if (delta_cur > delta)
                delta = delta_cur;
        }
        
        if (step < 3)
            delta = 1e-3;
        // else {
        //     file_out << "delta: " << delta << " ";
        //     file_out << "dt: " << delta_t << " ";
        // }
        if (delta > delta1) {
            delta_t /= 2;
            if (step == 4) { 
                fill(base.begin(), base.end(), 0.);
                fill(base_prev.begin(), base_prev.end(), 0.);
                fill(base_prev_prev.begin(), base_prev_prev.end(), 0.);
            }
            base = base_prev;
            if (delta_t < smn) {
                cout << "Bad in Euler" << endl;
                return 1;
            }
        }
        else {
            step++;
            base_prev_prev = base_prev;
            base_prev = base;
            delta_t_prev = delta_t;
            tm_cur += delta_t;
            // file_out << "time: " << tm_cur << " " << endl;
            if (delta < delta2) 
                delta_t *= 2;
            file_out << tm_cur << " " << base[10] << " " << base[11] << " " << base[13] << " " << base[14] << endl;
        }
    }
    cout << endl;
    cout << "Количество шагов: " << step << endl;
    cout << "Среднее количество итераций метода Ньютона: " << (double)newton_attempts / (double)step << endl;
    return 0;
}
