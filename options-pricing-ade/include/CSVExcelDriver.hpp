#ifndef CSVExcelDriver_HPP
#define CSVExcelDriver_HPP

#include <fstream>
#include <cmath>
#include "NumericMatrix.hpp"
#include "Vector.hpp"

// Much simplified Excel Driver, wasn't able to get the original working
class CSVExcelDriver {
public:
    template <class V, class I>
    void DumpMatrix(const NumericMatrix<V, I>& matrix, const Vector<double, I>& xMesh, const Vector<double, I>& yMesh, const std::string& filename) {
        std::ofstream file(filename);
        file << "Spot \\ Yield,";
        for (I j = yMesh.MinIndex(); j <= yMesh.MaxIndex(); ++j) file << yMesh[j] << (j == yMesh.MaxIndex() ? "" : ",");
        file << "\n";

        for (I i = matrix.MinRowIndex(); i <= matrix.MaxRowIndex(); ++i) {
            file << std::exp(xMesh[i]) << ",";
            for (I j = matrix.MinColumnIndex(); j <= matrix.MaxColumnIndex(); ++j) {
                file << matrix(i, j) << (j == matrix.MaxColumnIndex() ? "" : ",");
            }
            file << "\n";
        }
        file.close();
    }
};
#endif