#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>


constexpr double pi = 3.141592653589793238462643383279502884197;
constexpr double t = 1.0;
constexpr double Re = 100.0;

constexpr int INF_NORM = 1111;


void checker(const std::ifstream& infile) {
    if (!infile) {
        std::cerr << "Error: could not open file " << std::endl;
        std::exit(EXIT_FAILURE);
    }
}


std::vector<std::vector<double>> parser(std::string filename) {
    std::ifstream infile(filename);
    checker(infile);

    std::vector<std::vector<double>> data;
    std::string line;

    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        std::vector<double> row;
        double val;

        while (iss >> val) {
            row.push_back(val);
        }

        if (!row.empty()) {
            data.push_back(row);
        }
    }

    return data;
}

void printdataline(const std::vector<double>& data) {
    for (int j = 0; j < data.size(); j++) {
        std::cout << data[j] << " ";
    }
    std::cout << std::endl;
}

double line_error(const std::vector<double>& data) {
    double x = data[0];
    double y = data[1];
    double z = data[2];
    double u = data[3];
    double v = data[4];

    double F = std::exp(-8 * pi * pi * t / Re);
    double u_exact = std::sin(2 * pi * x) * std::cos(2 * pi * y) * F;
    double v_exact = -std::cos(2 * pi * x) * std::sin(2 * pi * y) * F;

    double velocity_sim = std::sqrt(u * u + v * v);
    double velocity_exact = std::sqrt(u_exact * u_exact + v_exact * v_exact);


    // return std::abs(velocity_sim - velocity_exact);
    // return std::abs(u_exact - u);
    return std::abs(v_exact - v);
}

double calculate_norm(const std::vector<std::vector<double>>& data, int n) {
    double norm = 0.0;
    if (n >= INF_NORM) {
        for (int i = 0; i < data.size(); i++) {
            double local_norm = line_error(data[i]);
            if (local_norm > norm) {
                norm = local_norm;
            }
        }
        return norm;
    }


    for (int i = 0; i < data.size(); i++) {
        norm += std::pow(line_error(data[i]), n);
    }
    norm /= data.size();
    norm = std::pow(norm, 1.0 / n);
    return norm;
}

int main_spatial() {


    std::vector<std::string> names = {"plt8/full8.txt", "plt16/full16.txt", "plt32/full32.txt", "plt64/full64.txt", "plt128/full128.txt", "plt256/full256.txt", "plt512/full512.txt"};

    std::vector<double> resolution;
    std::vector<double> norms_1;
    std::vector<double> norms_2;
    std::vector<double> norms_inf;
    std::cout << std::scientific;

    for (int i = 0; i < names.size(); i++) {
        std::vector<std::vector<double>> data = parser("../../Results/taylorgreencustom/spatial/" + names[i]);
        resolution.push_back(std::sqrt(data.size()));
        norms_1.push_back(calculate_norm(data, 1));
        norms_2.push_back(calculate_norm(data, 2));
        norms_inf.push_back(calculate_norm(data, INF_NORM));
        std::cout << "--------------------------------------------" << std::endl;
        std::cout << std::fixed;
        std::cout << "Resolution = " << (int)std::sqrt(data.size()) << " x " << (int)std::sqrt(data.size()) << std::endl;
        std::cout << std::scientific;
        std::cout << "Norm 1 = " << norms_1[i] << std::endl;
        std::cout << "Norm 2 = " << norms_2[i] << std::endl;
        std::cout << "Norm inf = " << norms_inf[i] << std::endl;
        std::cout << "--------------------------------------------" << std::endl;
    }

    // output each row includes:
    // N (resolution) ; norm1; order1; norm2; order2; norminf; orderinf
    std::vector<std::vector<double>> output;

    for (int i = 0; i < names.size(); i++) {
        std::vector<double> row;
        row.push_back(resolution[i]);
        row.push_back(norms_1[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_1[i - 1] / norms_1[i]) / std::log10(resolution[i] / resolution[i - 1]));
        }
        row.push_back(norms_2[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_2[i - 1] / norms_2[i]) / std::log10(resolution[i] / resolution[i - 1]));
        }
        row.push_back(norms_inf[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_inf[i - 1] / norms_inf[i]) / std::log10(resolution[i] / resolution[i - 1]));
        }
        output.push_back(row);
    }
    std::cout << std::setw(10) << "Resolution" << std::setw(15) << "Norm1" << std::setw(15) << "Order1"
              << std::setw(15) << "Norm2" << std::setw(15) << "Order2" << std::setw(15) << "NormInf"
              << std::setw(15) << "OrderInf" << std::endl;
    for (const auto& row : output) {
        std::cout << std::setw(10) << (int)row[0];
        std::cout << std::scientific;
        for (int i = 1; i < row.size(); i++) {
            if (i % 2 == 0) {
                std::cout << std::fixed << std::setprecision(2);
            }
            std::cout << std::setw(15) << row[i];
            if (i % 2 == 0) {
                std::cout << std::scientific << std::setprecision(6);
            }
        }
        std::cout << std::endl;
    }
    return 0;
}


int main_temporal() {


    std::vector<std::string> names = {"temporal1024/0.8/full1024.txt", "temporal1024/0.4/full1024.txt"};
    // std::vector<std::string> names = {"temporal256/0.01/full256.txt", "temporal256/0.005/full256.txt", "temporal256/0.0025/full256.txt"};
    // std::vector<std::string> names = {"temporal128/0.01/full128.txt", "temporal128/0.005/full128.txt", "temporal128/0.0025/full128.txt", "temporal128/0.00125/full128.txt"};


    std::vector<double> timestep = {0.8, 0.4};

    if (names.size() == 2) {
        timestep = {0.8, 0.4};
    } else if (names.size() == 3) {
        timestep = {0.8, 0.4, 0.2};
    } else if (names.size() == 4) {
        timestep = {0.8, 0.4, 0.2, 0.1};
    } else {
        std::cerr << "Invalid number of files" << std::endl;
        return 1;
    }

    std::vector<double> norms_1;
    std::vector<double> norms_2;
    std::vector<double> norms_inf;
    std::cout << std::scientific;

    for (int i = 0; i < names.size(); i++) {
        std::vector<std::vector<double>> data = parser("../../Results/taylorgreencustom/" + names[i]);
        norms_1.push_back(calculate_norm(data, 1));
        norms_2.push_back(calculate_norm(data, 2));
        norms_inf.push_back(calculate_norm(data, INF_NORM));
        std::cout << "--------------------------------------------" << std::endl;
        std::cout << std::fixed;
        std::cout << "timestep = " << timestep[i] << std::endl;
        std::cout << std::scientific;
        std::cout << "Norm 1 = " << norms_1[i] << std::endl;
        std::cout << "Norm 2 = " << norms_2[i] << std::endl;
        std::cout << "Norm inf = " << norms_inf[i] << std::endl;
        std::cout << "--------------------------------------------" << std::endl;
    }

    std::vector<std::vector<double>> output;

    for (int i = 0; i < names.size(); i++) {
        std::vector<double> row;
        row.push_back(timestep[i]);
        row.push_back(norms_1[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_1[i - 1] / norms_1[i]) / std::log10((1.0 / timestep[i]) / (1.0 / timestep[i - 1])));
        }
        row.push_back(norms_2[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_2[i - 1] / norms_2[i]) / std::log10((1.0 / timestep[i]) / (1.0 / timestep[i - 1])));
        }
        row.push_back(norms_inf[i]);
        if (i == 0) {
            row.push_back(0);
        } else {
            row.push_back(std::log10(norms_inf[i - 1] / norms_inf[i]) / std::log10((1.0 / timestep[i]) / (1.0 / timestep[i - 1])));
        }
        output.push_back(row);
    }
    std::cout << std::setw(10) << "timestep" << std::setw(15) << "Norm1" << std::setw(15) << "Order1"
              << std::setw(15) << "Norm2" << std::setw(15) << "Order2" << std::setw(15) << "NormInf"
              << std::setw(15) << "OrderInf" << std::endl;
    for (const auto& row : output) {
        std::cout << std::setw(10) << row[0];
        std::cout << std::scientific;
        for (int i = 1; i < row.size(); i++) {
            if (i % 2 == 0) {
                std::cout << std::fixed << std::setprecision(2);
            }
            std::cout << std::setw(15) << row[i];
            if (i % 2 == 0) {
                std::cout << std::scientific << std::setprecision(6);
            }
        }
        std::cout << std::endl;
    }
    return 0;
}


int main(int argc, char* argv[]) {
    std::string type = argv[1];
    std::cout << "argv = " << type << std::endl;

    if (type != "temporal" and type != "spatial") {
        std::cout << "ERROR: choose temporal or spatial as argv[0]" << std::endl;
        std::exit(EXIT_FAILURE);
    }

    if (type == "temporal")
        main_temporal();

    if (type == "spatial")
        main_spatial();


    return 0;
}
