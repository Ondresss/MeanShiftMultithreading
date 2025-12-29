//
// Created by andrew on 09/12/2025.
//

#pragma once
#include <vector>
#include <mutex>
#include <thread>
#include <cmath>
#include <functional>
#include <fstream>
#include <sstream>
#include <iostream>
class MeanShift {
public:
    struct Point {
        std::vector<double> vec;
        int clusterIndex;
        std::vector<double> mode;
    };
    MeanShift(const std::vector<Point>& points,double bandwidth,double convergenceTol)
    : points(points), bandwidth(bandwidth), convergenceTol(convergenceTol) {
        for (auto& point : this->points) {
            point.clusterIndex = -1;
            point.mode.clear();
            point.mode.resize(point.vec.size(),0);
        }
    }
    void run(int noThreads,double mergeTol);
    [[nodiscard]] const std::vector<Point>& getPoints() const { return points; }

    static void loadPoints(const std::string& filename, std::vector<Point>& points);

private:
    void distributePointsToThreads(int noThreads);
    void calculateModes(const std::tuple<int,int>& bounds);
    void calculateCenters(double mergeTol);
    [[nodiscard]] double getGaussKernel(double distance) const;
    std::vector<Point> points;
    std::vector<Point> centers;
    std::vector<std::thread> threads;
    double bandwidth;
    double convergenceTol;

    std::function<double(const Point&,const Point& )> euclidVec = [](const Point& a,const Point& b) -> double {
        double sum = 0;
        for (int i = 0; i < a.vec.size(); ++i) {
            sum += (a.vec[i] - b.vec[i]) * (a.vec[i] - b.vec[i]);
        }
        return sqrt(sum);
    };

    std::function<double(const Point&,const Point& )> euclidMod = [](const Point& a,const Point& b) -> double {
        double sum = 0;
        for (int i = 0; i < a.mode.size(); ++i) {
            sum += (a.mode[i] - b.mode[i]) * (a.mode[i] - b.mode[i]);
        }
        return sqrt(sum);
    };
};

