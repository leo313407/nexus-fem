#include "mfem.hpp"
#include "nexus/linear_algebra/block_operator_graph.hpp"

#include <cmath>
#include <iostream>
#include <map>
#include <vector>

int main()
{
    mfem::Array<int> offsets({0, 2, 3});
    mfem::DenseMatrix mass(2);
    mass = 0.0;
    mass(0, 0) = 2.0;
    mass(1, 1) = 3.0;
    mfem::DenseMatrix mixed(1, 2);
    mixed(0, 0) = 4.0;
    mixed(0, 1) = 5.0;
    mfem::TransposeOperator transpose(&mixed);

    mfem::BlockOperator saddle(offsets);
    saddle.SetBlock(0, 0, &mass);
    saddle.SetBlock(0, 1, &transpose);
    saddle.SetBlock(1, 0, &mixed);
    // The unset (1,1) block is the required zero block.
    mfem::Vector x(3), y(3);
    x[0] = 1.0;
    x[1] = 2.0;
    x[2] = 3.0;
    saddle.Mult(x, y);
    const double saddle_error = std::abs(y[0] - 14.0) + std::abs(y[1] - 21.0) +
                                std::abs(y[2] - 14.0);

    mfem::Array<int> row_offsets({0, 1});
    mfem::Array<int> column_offsets({0, 2});
    mfem::BlockOperator rectangular(row_offsets, column_offsets);
    rectangular.SetBlock(0, 0, &mixed);
    mfem::Vector trial(2), test(1);
    trial[0] = 2.0;
    trial[1] = -1.0;
    rectangular.Mult(trial, test);
    const double rectangular_error = std::abs(test[0] - 3.0);

    mfem::DenseMatrix extra(2);
    extra = 0.0;
    extra(0, 0) = 1.0;
    extra(1, 1) = 4.0;
    mfem::Array<int> sum_offsets({0, 2});
    std::vector<Nexus::BlockGraphEntry> contributions{
        {0, 0, 0, 1.0, false}, {0, 0, 1, 1.0, false}};
    std::map<std::size_t, mfem::Operator*> operators{{0, &mass}, {1, &extra}};
    Nexus::AssembledBlockOperator summed(sum_offsets, contributions, operators);
    mfem::Vector summed_x(2), summed_y(2);
    summed_x[0] = 1.0;
    summed_x[1] = 2.0;
    summed.op().Mult(summed_x, summed_y);
    const double summed_error = std::abs(summed_y[0] - 3.0) +
                                std::abs(summed_y[1] - 14.0);

    std::cout << "block_algebra saddle_error=" << saddle_error
              << " rectangular_error=" << rectangular_error
              << " summed_error=" << summed_error
              << " zero_block=implicit transpose_block=explicit" << std::endl;
    return saddle_error < 1.0e-14 && rectangular_error < 1.0e-14 &&
        summed_error < 1.0e-14 ? 0 : 1;
}
