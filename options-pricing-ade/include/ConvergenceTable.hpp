#ifndef ConvergenceTable_HPP
#define ConvergenceTable_HPP

#include <vector>
#include <string>
#include <fstream>
#include <iomanip>
#include "NumericMatrix.hpp"


// Created to export results for Chapter 7
class ConvergenceTable {
private:
    std::vector<int> spaceSteps;
    std::vector<int> timeSteps;
    NumericMatrix<double, int> results;
    std::string title;

public:
    ConvergenceTable(std::string name, std::vector<int> sSteps, std::vector<int> tSteps)
        : title(name), spaceSteps(sSteps), timeSteps(tSteps),
        results(sSteps.size(), tSteps.size(), 1, 1) {
    }

    void SetCell(int sIdx, int tIdx, double val) { results(sIdx + 1, tIdx + 1) = val; }

    void Export(std::string filename) {
        std::ofstream f(filename);
        f << "Refinement Table: " << title << "\nNY \\ NT,";
        for (int nt : timeSteps) f << nt << ",";
        f << "\n";
        for (int i = 0; i < spaceSteps.size(); ++i) {
            f << spaceSteps[i] << ",";
            for (int j = 0; j < timeSteps.size(); ++j) f << results(i + 1, j + 1) << ",";
            f << "\n";
        }
        f.close();
    }
};

#endif