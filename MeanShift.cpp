//
// Created by andrew on 09/12/2025.
//

#include "MeanShift.h"


void MeanShift::run(int noThreads, double mergeTol) {
    this->distributePointsToThreads(noThreads);
    this->calculateCenters(mergeTol);
    std::unordered_map<int, std::vector<Point>> pointsMap;
    for (const auto& point : points) {
        pointsMap[point.clusterIndex].push_back(point);
    }

    std::cout << "Number of Clusters: " << pointsMap.size() << "\n";
    for (const auto& [clusterId, clusterPoints] : pointsMap) {
        std::cout << "Cluster " << clusterId
                  << " has " << clusterPoints.size() << " points\n";
    }

}


void MeanShift::loadPoints(const std::string &filename, std::vector<Point> &points)
{
    std::ifstream inFile(filename);
    if (!inFile.is_open()) {
        throw std::runtime_error("Could not open file " + filename);
    }

    std::string line;
    bool headerSkipped = false;

    while (std::getline(inFile, line)) {
        if (!headerSkipped) {
            if (!std::isdigit(line[0])) {
                headerSkipped = true;
                continue;
            }
        }

        std::stringstream ss(line);
        std::string token;
        std::vector<double> values;

        std::getline(ss, token, ',');

        while (std::getline(ss, token, ',')) {
            values.push_back(std::stod(token));
        }

        Point p;
        p.vec = values;
        p.clusterIndex = -1;
        p.mode = values;

        points.push_back(p);
    }

    inFile.close();
}


void MeanShift::distributePointsToThreads(int noThreads) {
    std::size_t noPoints = this->points.size();
    int chunk = ( noPoints + noThreads - 1 ) / noThreads;
    this->threads.clear();
    for (int i = 0; i < noThreads; ++i) {
        std::tuple<int,int> bounds = {chunk * i, std::min((chunk * i) + chunk, static_cast<int>(noPoints))};
        this->threads.emplace_back(&MeanShift::calculateModes,this,bounds);
    }
    for (auto& thread : this->threads) {
        if (thread.joinable()) thread.join();
    }
}

void MeanShift::calculateModes(const std::tuple<int,int>& bounds) {
    const auto& [start,end] = bounds;
    for (int i = start; i < end; ++i) {
        auto& point = this->points.at(i);
        Point previous = point;
        Point current = point;
        do {
            previous = current;
            double denominator = 0;
            std::vector<double> numerator(current.vec.size(), 0.0);
            for (int j = 0; j < this->points.size(); ++j) {
                if (i == j) continue;
                double distance = euclidVec(current, this->points.at(j));
                double w = this->getGaussKernel(distance);
                for (size_t d = 0; d < current.vec.size(); ++d)
                    numerator.at(d) += w * this->points.at(j).vec.at(d);
                denominator += w;
            }
            std::vector<double> modeVec(current.vec.size());
            for (size_t d = 0; d < current.vec.size(); ++d)
                modeVec.at(d) = numerator.at(d) / denominator;
            current.mode = modeVec;

        } while (euclidMod(current,previous) > this->convergenceTol);
        point.mode = current.mode;
    }
}
void MeanShift::calculateCenters(double mergeTol) {
    this->centers.clear();

    for (auto& point : points) {
        bool centerFound = false;
        for (int i = 0; i < this->centers.size(); ++i) {
            double distance = euclidMod(point, centers[i]);
            if (distance <= mergeTol) {
                point.clusterIndex = i;
                centerFound = true;
                break;
            }
        }
        if (!centerFound) {
            centers.push_back(point);
            point.clusterIndex = centers.size() - 1;
        }
    }
}


double MeanShift::getGaussKernel(double distance) const {

    double val = -( (distance*distance) / ( 2 * this->bandwidth * this->bandwidth ) );
    return std::exp(val);
}
