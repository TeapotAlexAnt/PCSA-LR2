#ifndef EDUMMA_LAB_2026_RK6_11M_ANTONOVAA_LAB1_H
#define EDUMMA_LAB_2026_RK6_11M_ANTONOVAA_LAB1_H

#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <algorithm>
#include <map>
#include <omp.h>

using namespace std;

class Shape {
protected:
    static size_t counter_;
    size_t id_;
    bool excluded_;
    int _boundtype;
public:
    Shape();
    virtual double CalculateFunction(double, double);
    virtual pair<double, double> CalculateDerivative(double, double);
    virtual bool IsInside(double, double);
    virtual pair<double, double> GetXIntersection(double); 
    virtual pair<double, double> GetYIntersection(double); 
    virtual pair<double, double> GetSize();
    virtual int GetBoundaryType();
    [[nodiscard]] size_t GetId() const;
    [[nodiscard]] bool IsExcluded() const;
    bool operator==(size_t) const;
};

class RectangleShape : public Shape {
private:
    double a_;
    double b_;
    double h_x_;
    double h_y_;
public:
    RectangleShape(double, double, double, double, bool, int);
    double CalculateFunction(double, double) override;
    pair<double, double> CalculateDerivative(double, double) override;
    bool IsInside(double, double) override;
    pair<double, double> GetXIntersection(double) override;
    pair<double, double> GetYIntersection(double) override;
    pair<double, double> GetSize() override;
};

class CircleShape : public Shape {
private:
    double a_;
    double b_;
    double h_x_;
    double h_y_;
public:
    CircleShape(double, double, double, double, bool, int);
    double CalculateFunction(double, double) override;
    pair<double, double> CalculateDerivative(double, double) override;
    bool IsInside(double, double) override;
    pair<double, double> GetXIntersection(double) override;
    pair<double, double> GetYIntersection(double) override;
    pair<double, double> GetSize() override;
};

class ArcShape : public Shape {
private:
    double a_;
    double b_;
    double h_x_;
    double h_y_;
public:
    ArcShape(double, double, double, double, bool, int);
    double CalculateFunction(double, double) override;
    pair<double, double> CalculateDerivative(double, double) override;
    pair<double, double> GetXIntersection(double) override;
    pair<double, double> GetYIntersection(double) override;
    pair<double, double> GetSize() override;
    bool IsInside(double, double) override;
};

class Plate {
private:
    vector<Shape*> shapes_;
    double _w;
    double _h;
    void Updsize();
public:
    Plate();
    ~Plate();
    double IsInside(double, double);
    double Width() const;
    double Height() const;
    bool AddShape(const string&, map<string, double>&, bool, int);
    bool DeleteShape(size_t);
    pair<double, double> GetYBoundary(double, double);
    pair<double, double> GetXBoundary(double, double);
    vector<size_t> GetIds();
    Shape* GetShapeAtPoint(double, double);
};

class GridNode {
    double _x;
    double _y;
    double _t;
    int _btype;
    GridNode* _left;
    GridNode* _right;
    GridNode* _above;
    GridNode* _below;
public:
    GridNode(double x = 0., double y = 0., int type = 0., double t = 0.): _x(x), _y(y), _t(t), _left(nullptr), _right(nullptr), _above(nullptr), _below(nullptr), _btype(type) {}
    double T() const;
    double X() const;
    double Y() const;
    double Dist(const GridNode*) const;
    void ConnectHorizontal(GridNode*, GridNode*);
    void ConnectVertical(GridNode*, GridNode*);
    GridNode*& l();
    GridNode*& r();
    GridNode*& u();
    GridNode*& d();
    void SetTemperature(double);
    bool IsBoundaryNode();
    void SetBoundaryType(int);
};

class Grid {
    vector<vector<GridNode*>> _grid;
    vector<GridNode*> _hlines;
    vector<GridNode*> _vlines;
    Plate& _plate;
    double _step;
    void ConnectHorizontal();
    void ConnectVertical();
    void RemoveNode(int, int);
    void Adapt();
public:
    Grid(Plate&, double);
    void ShowLinks();
    vector<vector<GridNode*>>& Nodes();
    vector<GridNode*>& LineX();
    vector<GridNode*>& LineY();
    ~Grid();
};

class HeatSystem {
    Plate& _plate;
    Grid _grid;
    double _a1;
    double _a2;
    double _step;
public:
    HeatSystem(Plate& plate, double step = 10., double a1 = 1., double a2 = -1.): _plate(plate), _grid(plate, step), _a1(a1), _a2(a2 < 0 ? a1 : a2), _step(step) {}
    void SetBoundaryConditions(int, int, int, int);
    vector<vector<GridNode*>>& Nodes();
    vector<GridNode*>& LineX();
    vector<GridNode*>& LineY();
    double step() const;
    double a1() const;
    double a2() const;
};

class HeatSolver {
    double _dt;
    vector<double> ThomasMethod(vector<vector<double>>&, vector<double>&) const;
    void SolveLineSystem(HeatSystem&, vector<GridNode*>&) const;
    string _name_1;
    string _name_2;
    int _num_threads;
public:
    HeatSolver(string name_1, string name_2, double dt = 1., int num_threads = 0): _dt(dt), _name_1(name_1), _name_2(name_2), _num_threads(num_threads) {}
    void SetNumThreads(int threads) { _num_threads = threads; }
    int GetNumThreads() const { return _num_threads; }
    void SolveExplicitMethod(HeatSystem&, double) const;
    void SolveImplicitMethod(HeatSystem&, double) const;
};

#endif // EDUMMA_LAB_2026_RK6_11M_ANTONOVAA_LAB1_H