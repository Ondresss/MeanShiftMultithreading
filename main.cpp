//
// Created by andrew on 09/12/2025.
//

#include "MeanShift.h"
#include <vector>

int main() {

    std::vector<MeanShift::Point> points;

    MeanShift::loadPoints("../mnist_small.csv", points);
    MeanShift meanShift(points, 120, 1e-3);
    meanShift.run(4, 2420.0);

    return 0;
}