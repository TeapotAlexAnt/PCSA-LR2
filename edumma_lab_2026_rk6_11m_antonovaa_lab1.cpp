#include <omp.h>
#include <iostream>
#include <fstream>
#include <unistd.h>
#include <iomanip>
#include <sstream>
#include <cmath>
#include <unordered_map>

#include "edumma_lab_2026_rk6_11m_antonovaa_lab1.h"
using namespace std;

#define MORE_STP 10.0	// Задание большого шага сетки
#define LESS_STP 1.5	// Задание мелкого шага сетки

int num_threads = 1;
bool write_file = false;
int temp_ix = 1;

size_t Shape::counter_ = 0;
double Shape::CalculateFunction(double, double) {
    return 0;
}
pair<double, double> Shape::CalculateDerivative(double, double) {
    return {0, 0};
}
pair<double, double> Shape::GetSize()
{
	return {0, 0};
}
bool Shape::IsInside(double, double) {
    return false;
}
pair<double, double> Shape::GetXIntersection(double)
{
	return {0, 0};
}
pair<double, double> Shape::GetYIntersection(double)
{
	return {0, 0};
}
Shape::Shape() {
    id_ = counter_++;
    excluded_ = false;
}
size_t Shape::GetId() const {
    return id_;
}
bool Shape::IsExcluded() const {
    return excluded_;
}
int Shape::GetBoundaryType() {return _boundtype;}
bool Shape::operator==(size_t id) const {
    return id_ == id;
}

RectangleShape::RectangleShape(double a, double b, double h_x, double h_y, bool excluded, int btype) : a_(a), b_(b), h_x_(h_x), h_y_(h_y) {
    excluded_ = excluded;
    _boundtype = btype;
}
pair<double, double> RectangleShape::GetXIntersection(double y)
{
	return {0.5 / h_x_ + a_, -0.5 / h_x_ + a_};
}
pair<double, double> RectangleShape::GetYIntersection(double x)
{
	return {0.5 / h_y_ + b_, -0.5 / h_y_ + b_};
}
pair<double, double> RectangleShape::GetSize()
{
	return {1 / h_x_, 1 / h_y_};
}
double RectangleShape::CalculateFunction(double x, double y) {
    return max(h_x_ * abs(x - a_), h_y_ * abs(y - b_));
}
pair<double, double> RectangleShape::CalculateDerivative(double x, double y) {
    return {(h_x_ / 2) * ((x - a_) / abs(x - a_)), (h_y_ / 2) * ((y - b_) / abs(y - b_))};
}
bool RectangleShape::IsInside(double x, double y) {
    return CalculateFunction(x, y) <= 0.5;
}

CircleShape::CircleShape(double a, double b, double h_x, double h_y, bool excluded, int btype) : a_(a), b_(b), h_x_(h_x), h_y_(h_y) {
    excluded_ = excluded;
    _boundtype = btype;
}

pair<double, double> CircleShape::GetYIntersection(double x)
{
	return {sqrt(1 - pow((h_x_ * (x - a_)), 2))/h_y_ + b_, -sqrt(1 - pow((h_x_ * (x - a_)), 2))/h_y_ + b_};
}
pair<double, double> CircleShape::GetXIntersection(double y)
{
	return {sqrt(1 - pow((h_y_ * (y - b_)), 2))/h_x_ + a_, -sqrt(1 - pow((h_y_ * (y - b_)), 2))/h_x_ + a_};
}
double CircleShape::CalculateFunction(double x, double y) {
    return pow(h_x_ * (x - a_), 2) + pow(h_y_ * (y - b_), 2);
}
pair<double, double> CircleShape::CalculateDerivative(double x, double y) {
    return {2 * h_x_ * (x - a_), 2 * h_y_ * (y - b_)};
}
pair<double, double> CircleShape::GetSize()
{
	return {1 / h_x_, 1 / h_y_};
}
bool CircleShape::IsInside(double x, double y) {
    return CalculateFunction(x, y) <= 1;
}

ArcShape::ArcShape(double a, double b, double h_x, double h_y, bool excluded, int btype): a_(a), b_(b), h_x_(h_x), h_y_(h_y) {
    excluded_ = excluded;
    _boundtype = btype;
}
pair<double, double> ArcShape::GetYIntersection(double x)
{
	return {sqrt(1 - pow((h_x_ * (x - a_)), 2))/h_y_ + b_, sqrt(1 - pow((h_x_ * (x - a_)), 2))/h_y_ + b_};
}
pair<double, double> ArcShape::GetXIntersection(double y)
{
	return {sqrt(1 - pow((h_y_ * (y - b_)), 2))/h_x_ + a_, sqrt(1 - pow((h_y_ * (y - b_)), 2))/h_x_ + a_};
}
double ArcShape::CalculateFunction(double x, double y) {
    if (x >= a_ && y >= b_) {
        return pow(h_x_ * (x - a_), 2) + pow(h_y_ * (y - b_), 2);
    }
    return -1.0;
}
pair<double, double> ArcShape::CalculateDerivative(double x, double y) {
    if (x >= a_ && y >= b_) {
        return {2 * h_x_ * (x - a_), 2 * h_y_ * (y - b_)};
    }
    if (x < a_) {
        cout << "x < a\n";
    }
    if (y < b_) {
        cout << "y < b\n";
    }
    return {-1.0, -1.0};
}
pair<double, double> ArcShape::GetSize()
{
	return {1 / h_x_, 1 / h_y_};
}
bool ArcShape::IsInside(double x, double y) {
    return CalculateFunction(x, y) >= 1;
}

double GridNode::X() const {return _x;}
double GridNode::Y() const {return _y;}
double GridNode::T() const 
{
	if (!_btype)
		return _t;
	if (_btype == 1)
		return 100.;
	if (_btype == 2)
	{
		if (!_left)
			if (_right)
				return _right->T();
		if (!_right)
			if (_left)
				return _left->T();
 		if (!_above)
			if (_below)
				return _below->T();
		if (!_below)
			if (_above)
				return _above->T();
		if (_right && _left)
		{
			if (_right->IsBoundaryNode())
				return _left->T();
			return _right->T();
		}
		if (_above && _below)
		{
			if (_above->IsBoundaryNode())
				return _below->T();
			return _above->T();
		}
	}
	if (_btype == 3)
	{
		if (!_left)
			if (_right)
				return _right->T() / (1 + Dist(_right));
		if (!_right)
			if (_left)
				return _left->T() / (1 + Dist(_left));
		if (!_above)
			if (_below)
				return _below->T() / (1 + Dist(_below));
		if (!_below)
			if (_above)
				return _above->T() / (1 + Dist(_above));
		if (_right && _left)
		{
			if (_right->IsBoundaryNode())
				return _left->T() / (1 + Dist(_left));
			return _right->T() / (1 + Dist(_right));
		}
		if (_above && _below)
		{
			if (_above->IsBoundaryNode())
				return _below->T() / (1 + Dist(_below));
			return _above->T() / (1 + Dist(_above));
		}
	}
	return 0.;
}
double GridNode::Dist(const GridNode* to) const 
{
    return std::abs(_x - to->_x) + std::abs(_y - to->_y);
}
GridNode*& GridNode::l() {return _left;}
GridNode*& GridNode::r() {return _right;}
GridNode*& GridNode::u() {return _above;}
GridNode*& GridNode::d() {return _below;}
void GridNode::ConnectHorizontal(GridNode* l, GridNode* r)
{
	_left = l;
	_right = r;
}
void GridNode::ConnectVertical(GridNode* d, GridNode* u)
{
	_below = d;
	_above = u;
}
void GridNode::SetTemperature(double t)
{
	_t = t;
}
bool GridNode::IsBoundaryNode() {return _btype;}
void GridNode::SetBoundaryType(int type) {_btype = type;}

Plate::Plate(): _w(0), _h(0) {}
double Plate::IsInside(double x, double y) 
{
    for (auto shape: shapes_) 
    {
        if (shape->IsExcluded()) 
        {
            if (shape->IsInside(x, y)) 
            {
                return false;
            }
        } 
        else 
        {
            if (shape->IsInside(x, y)) 
            {
                return true;
            }
        }
    }
    return false;
}
void Plate::Updsize()
{
	for (auto shape : shapes_)
	{
		_w = max(_w, shape->GetSize().first);
		_h = max(_h, shape->GetSize().second);
	}
}
bool Plate::AddShape(const string &name, map<string, double> &args, bool excluded, int btype) {
    if (name == "Rectangle") {
        shapes_.push_back(new RectangleShape(args["a"], args["b"], args["h_x"], args["h_y"], excluded, btype));
        Updsize();
        return true;
    } else if (name == "Circle") {
        shapes_.push_back(new CircleShape(args["a"], args["b"], args["h_x"], args["h_y"], excluded, btype));
        Updsize();
        return true;
    } else if (name == "Arc") {
        shapes_.push_back(new ArcShape(args["a"], args["b"], args["h_x"], args["h_y"], excluded, btype));
        Updsize();
        return true;
    }
    return false;
}
pair<double, double> Plate::GetXBoundary(double x, double y)
{
	for (auto shape: shapes_) 
	{
		if (shape->IsInside(x, y)) 
		{
			return shape->GetXIntersection(y);
		} 
	}
	return {0, 0};
}
pair<double, double> Plate::GetYBoundary(double x, double y)
{
	for (auto shape: shapes_) 
	{
		if (shape->IsInside(x, y)) 
		{
			return shape->GetYIntersection(x);
		} 
	}
	return {0, 0};
}
double Plate::Width() const
{
	return _w;
}
double Plate::Height() const
{
	return _h;
}
bool Plate::DeleteShape(size_t id) {
    return false;
}
vector<size_t> Plate::GetIds() {
    vector<size_t> ids;
    ids.reserve(shapes_.size());
    for (auto shape: shapes_) {
        ids.push_back(shape->GetId());
    }
    return ids;
}
Shape* Plate::GetShapeAtPoint(double x, double y)
{
	for (auto shape: shapes_) 
	{
		if (shape->IsInside(x, y)) 
		{
			return shape;
		}
	}
	return shapes_.back();
}
Plate::~Plate() 
{
	for (auto shape : shapes_)
		delete shape;
}

Grid::Grid(Plate& plate, double step): _plate(plate), _step(step)
{
	for (double y = 0; y <= _plate.Height(); y += _step)
	{
		_grid.push_back(vector<GridNode*>());
		for (double x = 0; x <= _plate.Width(); x += _step)
		{
			_grid.back().push_back(new GridNode(x, y));
		}
	}
	ConnectHorizontal();
	ConnectVertical();
	Adapt();
}
void Grid::ConnectHorizontal()
{
	for (int i = 0; i < _grid.size(); i++)
	{
		_grid[i][0]->ConnectHorizontal(nullptr, _grid[i][1]);
		for (int j = 1; j < _grid[i].size() - 1; j++)
			_grid[i][j]->ConnectHorizontal(_grid[i][j - 1], _grid[i][j + 1]);
		_grid[i].back()->ConnectHorizontal(_grid[i][_grid[i].size() - 2], nullptr);
	}
	for (int i = 0; i < _grid.size(); i++)
		_hlines.push_back(_grid[i][0]);
}
void Grid::ConnectVertical()
{
	for (int j = 0; j < _grid[0].size(); j++)
	{
		_grid[0][j]->ConnectVertical(nullptr, _grid[1][j]);
		for (int i = 1; i < _grid.size() - 1; i++)
			_grid[i][j]->ConnectVertical(_grid[i - 1][j], _grid[i + 1][j]);
		_grid[_grid.size() - 1][j]->ConnectVertical(_grid[_grid.size() - 2][j], nullptr);
	}
	for (int i = 0; i < _grid[0].size(); i++)
		_vlines.push_back(_grid[0][i]);
}
void Grid::Adapt()
{
	for (int i = 0; i < _grid.size(); i++)
	{
		int s = _grid[i].size();
		for (int j = 0; j < s; j++)
		{
			if (!_plate.IsInside(_grid[i][j]->X(), _grid[i][j]->Y()))
			{
				RemoveNode(i, j);
				j--;
				s--;
			}
		}
	}
}
void Grid::ShowLinks()
{
	for (auto line : _grid)
	{
		for (auto node : line)
		{
			if (node->d())
				cout << "|  ";
		}
		cout << '\n';
		for (auto node : line)
		{
			if (node->l())
			{
				cout << '-';
			}
			cout << 'N';
			if (node->r())
			{
				cout << '-';
			}
			else
			{
				cout << '\n';
			}	
		}
		for (auto node : line)
		{
			if (node->u())
				cout << "|";
			cout << "  ";
		}
		cout << '\n';
	}
}
void Grid::RemoveNode(int i, int j)
{
	GridNode* node = _grid[i][j];
	double bndX1 = _plate.GetXBoundary(node->X(), node->Y()).first;
	double bndX2 = _plate.GetXBoundary(node->X(), node->Y()).second;
	double bndY1 = _plate.GetYBoundary(node->X(), node->Y()).first;
	double bndY2 = _plate.GetYBoundary(node->X(), node->Y()).second;
	int btype = _plate.GetShapeAtPoint(node->X(), node->Y())->GetBoundaryType();
	if (node->l())
	{
		if (node->l()->X() != bndX2 && node->l()->X() != bndX1)
		{
			if (bndX1 != bndX2)
			{
				GridNode* left = new GridNode(bndX2, node->Y(), btype);
				GridNode* right = new GridNode(bndX1, node->Y(), btype);
				node->l()->r() = left;
				if (node->r())
					node->r()->l() = right;
				left->ConnectHorizontal(node->l(), right);
				right->ConnectHorizontal(left, node->r());
				node->l() = right;
				_grid[i].push_back(left);
				_grid[i].push_back(right);
			}
			else
			{
				GridNode* left = new GridNode(bndX2, node->Y(), btype);
				node->l()->r() = left;
				if (node->r())
					node->r()->l() = left;
				left->ConnectHorizontal(node->l(), node->r());
				node->l() = left;
				_grid[i].push_back(left);
			}
		}
		else
			node->l()->r() = node->r();
	}
	if (node->r())
	{
		node->r()->l() = node->l();
	}
	if (node->d())
	{
		if (node->d()->Y() != bndY2 && node->d()->Y() != bndY1)
		{
			if (bndY2 != bndY1)
			{
				GridNode* down = new GridNode(node->X(), bndY2, btype);
				GridNode* up = new GridNode(node->X(), bndY1, btype);
				node->d()->u() = down;
				if (node->u())
					node->u()->d() = up;
				down->ConnectVertical(node->d(), up);
				up->ConnectVertical(down, node->u());
				node->d() = up;
				_grid[i].push_back(down);
				_grid[i].push_back(up);
			}
			else
			{
				GridNode* down = new GridNode(node->X(), bndY2, btype);
				node->d()->u() = down;
				if (node->u())
					node->u()->d() = down;
				down->ConnectVertical(node->d(), node->u());
				node->d() = down;
				_grid[i].push_back(down);
			}
		}
		else
			node->d()->u() = node->u();
	}
	if (node->u())
	{
		node->u()->d() = node->d();
	}
	_grid[i].erase(_grid[i].begin() + j);
	delete node;
}
vector<vector<GridNode*>>& Grid::Nodes() {return _grid;}
vector<GridNode*>& Grid::LineX()  {return _hlines;}
vector<GridNode*>& Grid::LineY()  {return _vlines;}
Grid::~Grid()
{
	for (auto line : _grid)
		for (auto node : line)
			delete node;
}

void HeatSystem::SetBoundaryConditions(int l, int t, int r, int b)
{
	GridNode* cur = _grid.LineX().front();
	while (cur)
	{
		cur->SetBoundaryType(b);
		cur = cur->r();
	}
	cur = _grid.LineX().back();
	while (cur)
	{
		cur->SetBoundaryType(t);
		cur = cur->r();
	}
	cur = _grid.LineY().front();
	while (cur)
	{
		cur->SetBoundaryType(l);
		cur = cur->u();
	}
	cur = _grid.LineY().back();
	while (cur->u())
	{
		cur->SetBoundaryType(r);
		cur = cur->u();
	}
}
vector<vector<GridNode*>>& HeatSystem::Nodes() {return _grid.Nodes();}
vector<GridNode*>& HeatSystem::LineX() {return _grid.LineX();}
vector<GridNode*>& HeatSystem::LineY()  {return _grid.LineY();}
double HeatSystem::step() const {return _step;}
double HeatSystem::a1() const {return _a1;}
double HeatSystem::a2() const {return _a2;}

GridNode* FindNearestNode(vector<vector<GridNode*>>& nodes, double x, double y) {
    GridNode* nearest = nullptr;
    double min_dist = 1e10;
    
    for (auto& line : nodes) {
        for (auto node : line) {
            double dist = sqrt(pow(node->X() - x, 2) + pow(node->Y() - y, 2));
            if (dist < min_dist) {
                min_dist = dist;
                nearest = node;
            }
        }
    }
    return nearest;
}

double FindTimeToTemperature(HeatSystem& sys, double target_x, double target_y, double target_temp, double tstop, double dt) {
    GridNode* target_node = FindNearestNode(sys.Nodes(), target_x, target_y);
    if (!target_node) return -1;
    
    double current_time = 0;
    while (current_time < tstop) {
        if (abs(target_node->T() - target_temp) < 0.1) {
            return current_time;
        }
        current_time += dt;
    }
    return -1;
}

struct LineSegment {
    std::vector<GridNode*> nodes;
    std::vector<double> alph;
    std::vector<double> inv_d;
    double a_inner;
    double a_last;
    double inv_d_last;
    double k_front;
    double k_back;
    int size;
};

void HeatSolver::SolveImplicitMethod(HeatSystem& sys, double tstop) const
{
    if (num_threads > 0) {
        omp_set_num_threads(num_threads);
    }
    ofstream ImplicitOut;

    if (write_file) {
        write_file = (_name_2 != "/dev/null");
    }
    if (write_file) {
        ImplicitOut.open(_name_2);
    }

    bool target_reached = false;
    GridNode* target_node = nullptr;
    double min_dist = 1e10;

    for (auto& line : sys.Nodes()) {
        for (auto node : line) {
            double dist = sqrt(pow(node->X() - 150, 2) + pow(node->Y() - 150, 2));
            if (dist < min_dist) {
                min_dist = dist;
                target_node = node;
            }
        }
    }

    double t0 = omp_get_wtime();

    double h = sys.step();
    double h2 = h * h;
    double a1 = sys.a1();
    double inv_dt = 1.0 / _dt;
    double val1 = a1 / h2;
    double val2 = -(2.0 * a1) / h2 - inv_dt;

    // Один раз собираем все отрезки строк/столбцов и предвычисляем прогоночные коэффициенты alph и 1/d
    auto build_segment = [&](std::vector<GridNode*>& n, std::vector<LineSegment>& out) {
        if (n.size() <= 2) return;
        LineSegment seg;
        seg.nodes = std::move(n);
        seg.size = static_cast<int>(seg.nodes.size()) - 2;
        double mu1 = seg.nodes.front()->Dist(seg.nodes[1]) / h;
        double mu2 = seg.nodes.back()->Dist(seg.nodes[seg.nodes.size() - 2]) / h;
        seg.k_front = -(2.0 * a1) / (mu1 * (mu1 + 1.0) * h2);
        seg.k_back  = -(2.0 * a1) / (mu2 * (mu2 + 1.0) * h2);
        seg.a_inner = val1;

        int row = seg.size - 1;
        double a00 = -(2.0 * a1) / (mu1 * h2) - inv_dt;
        double a01 = (2.0 * a1) / ((mu1 + 1.0) * h2);
        double al1 = (2.0 * a1) / ((mu2 + 1.0) * h2);
        double al2 = -(2.0 * a1) / (mu2 * h2) - inv_dt;
        seg.a_last = al1;

        if (row > 0) {
            seg.alph.resize(row);
            seg.inv_d.resize(row);
            seg.inv_d[0] = 1.0 / a00;
            seg.alph[0] = -a01 * seg.inv_d[0];
            for (int i = 1; i < row; ++i) {
                double d = val1 * seg.alph[i - 1] + val2;
                seg.inv_d[i] = 1.0 / d;
                seg.alph[i] = -val1 * seg.inv_d[i];
            }
            seg.inv_d_last = 1.0 / (al2 + al1 * seg.alph[row - 1]);
        } else {
            seg.inv_d_last = 1.0 / a00;
        }
        out.push_back(std::move(seg));
    };

    int num_lines_x = static_cast<int>(sys.LineX().size());
    int num_lines_y = static_cast<int>(sys.LineY().size());

    std::vector<LineSegment> x_segs, y_segs;
    x_segs.reserve(num_lines_x * 2);
    y_segs.reserve(num_lines_y * 2);

    for (int i = 1; i < num_lines_x - 1; ++i) {
        std::vector<GridNode*> seg_nodes;
        GridNode* cur = sys.LineX()[i];
        while (cur) {
            seg_nodes.push_back(cur);
            if (cur->r() && cur->r()->X() - cur->X() > h) {
                build_segment(seg_nodes, x_segs);
                seg_nodes.clear();
            }
            cur = cur->r();
        }
        build_segment(seg_nodes, x_segs);
    }

    for (int i = 1; i < num_lines_y - 1; ++i) {
        std::vector<GridNode*> seg_nodes;
        GridNode* cur = sys.LineY()[i];
        while (cur) {
            seg_nodes.push_back(cur);
            if (cur->u() && cur->u()->Y() - cur->Y() > h) {
                build_segment(seg_nodes, y_segs);
                seg_nodes.clear();
            }
            cur = cur->u();
        }
        build_segment(seg_nodes, y_segs);
    }

    int max_seg_size = 0;
    for (const auto& s : x_segs) max_seg_size = std::max(max_seg_size, s.size);
    for (const auto& s : y_segs) max_seg_size = std::max(max_seg_size, s.size);

    int nx_segs = static_cast<int>(x_segs.size());
    int ny_segs = static_cast<int>(y_segs.size());
    bool use_parallel = (num_threads > 1 && (nx_segs + ny_segs) > 120);

    auto solve_seg = [&](const LineSegment& seg, std::vector<double>& bet, std::vector<double>& x) {
        int size = seg.size;
        int row = size - 1;
        const auto& n = seg.nodes;

        double r0 = -n[1]->T() * inv_dt + seg.k_front * n.front()->T();
        if (row == 0) {
            n[1]->SetTemperature((r0 + seg.k_back * n.back()->T()) * seg.inv_d_last);
            return;
        }

        bet[0] = r0 * seg.inv_d[0];
        for (int i = 1; i < row; ++i) {
            double ri = -n[i + 1]->T() * inv_dt;
            bet[i] = (ri - seg.a_inner * bet[i - 1]) * seg.inv_d[i];
        }
        double r_last = -n[size]->T() * inv_dt + seg.k_back * n.back()->T();
        x[row] = (r_last - seg.a_last * bet[row - 1]) * seg.inv_d_last;
        for (int i = row - 1; i >= 0; --i) {
            x[i] = seg.alph[i] * x[i + 1] + bet[i];
        }
        for (int i = 0; i < size; ++i) {
            n[i + 1]->SetTemperature(x[i]);
        }
    };

    #pragma omp parallel if(use_parallel)
    {
        // По два переиспользуемых буфера на поток — 0 аллокаций внутри цикла по времени
        std::vector<double> bet(max_seg_size);
        std::vector<double> x(max_seg_size);

        for (double t = 0.0; t < tstop; t += _dt)
        {
            #pragma omp for schedule(static)
            for (int i = 0; i < nx_segs; ++i) {
                solve_seg(x_segs[i], bet, x);
            }

            #pragma omp for schedule(static)
            for (int i = 0; i < ny_segs; ++i) {
                solve_seg(y_segs[i], bet, x);
            }

            #pragma omp single
            {
                if (!target_reached && target_node && target_node->T() >= 40.0) {
                    cout << "Неявный (h = " << sys.step() << "): t = " << t << endl;
                    target_reached = true;
                }
                if (write_file) {
                    for (auto& line : sys.Nodes()) {
                        for (auto node : line)
                            ImplicitOut << t << " " << node->X() << " " << node->Y() << " " << node->T() << '\n';
                    }
                    ImplicitOut << "\n\n";
                }
            }
        }
    }

    double elapsed = omp_get_wtime() - t0;
    cout << "Неявный elapsed = " << elapsed << endl << endl;

    if (!target_reached) {
        cout << "Неявный (h = " << sys.step() << "): не достигнута" << endl;
    }
}

struct UniformSeg {
    int x0, x1;
};

struct ExplicitStencil {
    int idx, iL, iR, iD, iU;
    double cC, cL, cR, cD, cU, cConst;
};

void HeatSolver::SolveExplicitMethod(HeatSystem& sys, double tstop) const
{
    double t0 = omp_get_wtime();
    if (num_threads > 0) {
        omp_set_num_threads(num_threads);
    }
    ofstream ExplicitOut;
    if (write_file) {
        write_file = (_name_1 != "/dev/null");
    }
    if (write_file) {
        ExplicitOut.open(_name_1);
    }

    bool target_reached = false;
    GridNode* target_node = nullptr;
    double min_dist = 1e10;

    std::vector<GridNode*> interior_nodes;
    for (auto& line : sys.Nodes()) {
        for (auto node : line) {
            double dist = sqrt(pow(node->X() - 150, 2) + pow(node->Y() - 150, 2));
            if (dist < min_dist) {
                min_dist = dist;
                target_node = node;
            }
            if (!node->IsBoundaryNode()) {
                interior_nodes.push_back(node);
            }
        }
    }

    double h = sys.step();
    int max_ix = 0, max_iy = 0;
    for (auto node : interior_nodes) {
        int ix = static_cast<int>(std::llround(node->X() / h));
        int iy = static_cast<int>(std::llround(node->Y() / h));
        if (ix > max_ix) max_ix = ix;
        if (iy > max_iy) max_iy = iy;
    }
    int nx = max_ix + 2; // запас по 1 ячейке слева/справа
    int ny = max_iy + 2; // запас по 1 ячейке снизу/сверху

    std::unordered_map<GridNode*, int> node_2d;
    node_2d.reserve(interior_nodes.size() * 2);
    std::vector<double> T_curr(nx * ny, 0.0), T_next(nx * ny, 0.0);
    for (auto node : interior_nodes) {
        int ix = static_cast<int>(std::llround(node->X() / h));
        int iy = static_cast<int>(std::llround(node->Y() / h));
        int idx = iy * nx + ix;
        node_2d[node] = idx;
        T_curr[idx] = node->T();
        node->SetTemperature(0.0); // временно обнуляем для предрасчёта ГУ
    }

    double a_x = sys.a1();
    double a_y = sys.a2();

    // Определение максимального устойчивого шага по критерию КФЛ
    double min_dt = 1e9;
    for (auto node : interior_nodes) {
        double hL = node->Dist(node->l());
        double hR = node->Dist(node->r());
        double hD = node->Dist(node->d());
        double hU = node->Dist(node->u());
        double denom = 2.0 * a_x / (hL * hR) + 2.0 * a_y / (hD * hU);
        double dt_local = 1.0 / denom;
        if (dt_local < min_dt) min_dt = dt_local;
    }

    double dt_sub = min_dt * 0.9;
    int n_sub = std::max(1, static_cast<int>(std::ceil(_dt / dt_sub)));
    dt_sub = _dt / n_sub;

    double cX_uni = dt_sub * a_x / (h * h);
    double cY_uni = dt_sub * a_y / (h * h);
    double cC_uni = 1.0 - 2.0 * cX_uni - 2.0 * cY_uni;

    // Сворачиваем ГУ I/II/III рода в линейные коэффициенты один раз до расчёта
    auto resolve_neighbor = [&](GridNode* nb, int self_idx, double coeff,
                                int& out_idx, double& out_w, double& cC, double& cConst) {
        if (!nb->IsBoundaryNode()) {
            out_idx = node_2d[nb];
            out_w = coeff;
            return;
        }
        double b0 = nb->T();
        cConst += coeff * b0;
        out_idx = self_idx;
        out_w = 0.0;

        GridNode* cands[4] = {nb->l(), nb->r(), nb->u(), nb->d()};
        for (GridNode* cand : cands) {
            if (cand && !cand->IsBoundaryNode()) {
                cand->SetTemperature(1.0);
                double slope = nb->T() - b0;
                cand->SetTemperature(0.0);
                if (slope != 0.0) {
                    int idx = node_2d[cand];
                    if (idx == self_idx) {
                        cC += coeff * slope;
                    } else {
                        out_idx = idx;
                        out_w = coeff * slope;
                    }
                    break;
                }
            }
        }
    };

    // Разделяем регулярные узлы (для SIMD) и приграничные (в короткий список по строкам)
    std::vector<std::vector<int>> row_uni_xs(ny);
    std::vector<std::vector<ExplicitStencil>> row_irreg(ny);
    int max_dy = 1;

    for (auto node : interior_nodes) {
        int idx = node_2d[node];
        int ix = idx % nx;
        int iy = idx / nx;

        double hL = node->Dist(node->l());
        double hR = node->Dist(node->r());
        double hD = node->Dist(node->d());
        double hU = node->Dist(node->u());

        double cL = dt_sub * a_x * 2.0 / (hL * (hL + hR));
        double cR = dt_sub * a_x * 2.0 / (hR * (hL + hR));
        double cD = dt_sub * a_y * 2.0 / (hD * (hD + hU));
        double cU = dt_sub * a_y * 2.0 / (hU * (hD + hU));
        double cC = 1.0 - (cL + cR + cD + cU);
        double cConst = 0.0;

        ExplicitStencil s{};
        s.idx = idx;
        resolve_neighbor(node->l(), idx, cL, s.iL, s.cL, cC, cConst);
        resolve_neighbor(node->r(), idx, cR, s.iR, s.cR, cC, cConst);
        resolve_neighbor(node->d(), idx, cD, s.iD, s.cD, cC, cConst);
        resolve_neighbor(node->u(), idx, cU, s.iU, s.cU, cC, cConst);
        s.cC = cC;
        s.cConst = cConst;

        bool is_uni = (s.iL == idx - 1 && s.iR == idx + 1 && s.iD == idx - nx && s.iU == idx + nx &&
                       s.cConst == 0.0 &&
                       std::abs(s.cL - cX_uni) < 1e-13 && std::abs(s.cR - cX_uni) < 1e-13 &&
                       std::abs(s.cD - cY_uni) < 1e-13 && std::abs(s.cU - cY_uni) < 1e-13 &&
                       std::abs(s.cC - cC_uni) < 1e-13);

        if (is_uni) {
            row_uni_xs[iy].push_back(ix);
        } else {
            row_irreg[iy].push_back(s);
            max_dy = std::max(max_dy, std::abs(s.iL / nx - iy));
            max_dy = std::max(max_dy, std::abs(s.iR / nx - iy));
            max_dy = std::max(max_dy, std::abs(s.iD / nx - iy));
            max_dy = std::max(max_dy, std::abs(s.iU / nx - iy));
        }
    }

    // Собираем регулярные узлы каждой строки в непрерывные отрезки [x0, x1)
    std::vector<std::vector<UniformSeg>> row_segs(ny);
    for (int iy = 1; iy < ny - 1; ++iy) {
        auto& xs = row_uni_xs[iy];
        if (xs.empty()) continue;
        std::sort(xs.begin(), xs.end());
        int start = xs[0], prev = xs[0];
        for (size_t i = 1; i < xs.size(); ++i) {
            if (xs[i] != prev + 1) {
                row_segs[iy].push_back({start, prev + 1});
                start = xs[i];
            }
            prev = xs[i];
        }
        row_segs[iy].push_back({start, prev + 1});
    }

    // Восстанавливаем исходные температуры узлов
    for (auto node : interior_nodes) {
        node->SetTemperature(T_curr[node_2d[node]]);
    }
    int target_idx = (target_node && !target_node->IsBoundaryNode()) ? node_2d[target_node] : -1;

    auto update_row = [&](int iy, const double* src, double* dst, int off) {
        int base = iy * nx - off;
        for (const auto& seg : row_segs[iy]) {
            #pragma omp simd
            for (int ix = seg.x0; ix < seg.x1; ++ix) {
                int p = base + ix;
                dst[p] = cC_uni * src[p]
                       + cX_uni * (src[p - 1] + src[p + 1])
                       + cY_uni * (src[p - nx] + src[p + nx]);
            }
        }
        for (const auto& s : row_irreg[iy]) {
            dst[s.idx - off] = s.cConst + s.cC * src[s.idx - off]
                             + s.cL * src[s.iL - off] + s.cR * src[s.iR - off]
                             + s.cD * src[s.iD - off] + s.cU * src[s.iU - off];
        }
    };

    int n_rows = ny - 2; // рабочие строки 1 .. ny-2
    bool use_parallel = (num_threads > 1);

    #pragma omp parallel if(use_parallel)
    {
        int tid = omp_get_thread_num();
        int nthr = omp_get_num_threads();

        int y0 = 1 + (n_rows * tid) / nthr;
        int y1 = 1 + (n_rows * (tid + 1)) / nthr;

        // Глубина временного тайлинга B (число подшагов между барьерами)
        int B_tile = (nthr > 1) ? std::max(1, std::min(8, (n_rows / nthr) / 2)) : 1;
        int halo = B_tile * max_dy;
        int buf_y0 = std::max(0, y0 - halo);
        int buf_y1 = std::min(ny, y1 + halo);
        int buf_off = buf_y0 * nx;

        std::vector<double> locA, locB;
        if (nthr > 1 && y0 < y1) {
            locA.resize((buf_y1 - buf_y0) * nx, 0.0);
            locB.resize((buf_y1 - buf_y0) * nx, 0.0);
        }

        double* g_curr = T_curr.data();
        double* g_next = T_next.data();

        for (double t = 0.0; t < tstop; t += _dt)
        {
            if (nthr == 1) {
                for (int sub = 0; sub < n_sub; ++sub) {
                    for (int iy = 1; iy < ny - 1; ++iy) {
                        update_row(iy, g_curr, g_next, 0);
                    }
                    std::swap(g_curr, g_next);
                }
            } else {
                for (int sub = 0; sub < n_sub; sub += B_tile) {
                    int steps = std::min(B_tile, n_sub - sub);
                    if (y0 < y1) {
                        int c_y0 = std::max(0, y0 - steps * max_dy);
                        int c_y1 = std::min(ny, y1 + steps * max_dy);
                        std::copy(g_curr + c_y0 * nx, g_curr + c_y1 * nx,
                                  locA.data() + (c_y0 - buf_y0) * nx);

                        double* l_src = locA.data();
                        double* l_dst = locB.data();
                        for (int s = 0; s < steps; ++s) {
                            int rem = (steps - 1 - s) * max_dy;
                            int r_lo = std::max(1, y0 - rem);
                            int r_hi = std::min(ny - 1, y1 + rem);
                            for (int iy = r_lo; iy < r_hi; ++iy) {
                                update_row(iy, l_src, l_dst, buf_off);
                            }
                            std::swap(l_src, l_dst);
                        }
                        std::copy(l_src + (y0 - buf_y0) * nx, l_src + (y1 - buf_y0) * nx,
                                  g_next + y0 * nx);
                    }
                    #pragma omp barrier
                    std::swap(g_curr, g_next);
                }
            }

            #pragma omp single
            {
                if (!target_reached) {
                    double tt = (target_idx >= 0) ? g_curr[target_idx] : (target_node ? target_node->T() : 0.0);
                    if (tt >= 40.0) {
                        cout << "Явный (h = " << sys.step() << "): t = " << t << endl;
                        target_reached = true;
                    }
                }
                if (write_file) {
                    for (auto node : interior_nodes) {
                        node->SetTemperature(g_curr[node_2d[node]]);
                    }
                    for (auto& line : sys.Nodes()) {
                        for (auto node : line)
                            ExplicitOut << t << " " << node->X() << " " << node->Y() << " " << node->T() << '\n';
                    }
                    ExplicitOut << "\n\n";
                }
            }
        }

        #pragma omp single
        {
            if (g_curr != T_curr.data()) {
                T_curr.swap(T_next);
            }
        }
    }

    if (!write_file) {
        for (auto node : interior_nodes) {
            node->SetTemperature(T_curr[node_2d[node]]);
        }
    }

    double elapsed = omp_get_wtime() - t0;
    cout << "Явный elapsed = " << elapsed << endl << endl;

    if (!target_reached) {
        cout << "Явный (h = " << sys.step() << "): не достигнута" << endl;
    }
}

void HeatSolver::SolveLineSystem(HeatSystem& sys, vector<GridNode*>& n) const
{
	if (n.size() <= 2) return;
	int size = n.size() - 2;
	double mu1 =  n.front()->Dist(n[1]) / sys.step();
	double mu2 = n.back()->Dist(n[n.size() - 2]) / sys.step();
	double val2 = -(2 * sys.a1()) / (pow(sys.step(), 2)) - 1 / _dt;
	double val1 = sys.a1() / (pow(sys.step(), 2));
	vector<vector<double>> next(size);
	vector<double> right(size);
	for (int i = 0; i < next.size(); i++)
		next[i].resize(3, 0.0);
	next[0][0] = -(2 * sys.a1()) / (mu1 * pow(sys.step(), 2)) - 1 / _dt;
	next[0][1] = (2 * sys.a1()) / ((mu1 + 1) * pow(sys.step(), 2));
	next.back()[1] = (2 * sys.a1()) / ((mu2 + 1) * pow(sys.step(), 2));
	next.back()[2] = -(2 * sys.a1()) / (mu2 * pow(sys.step(), 2)) - 1 / _dt;
	for (int i = 1; i < size - 1; i++)
	{
		next[i][0] = val1;
		next[i][1] = val2;
		next[i][2] = val1;
	}
	for (int i = 0; i < right.size(); i++)
		right[i] = -n[i+1]->T() / _dt;
	right.front() += -(2 * sys.a1() * n.front()->T()) / (mu1 * (mu1 + 1) * pow(sys.step(), 2));
	right.back() += -(2 * sys.a1() * n.back()->T()) / (mu2 * (mu2 + 1) * pow(sys.step(), 2));
	vector<double> tmps = ThomasMethod(next, right);
	for (int i = 0; i < tmps.size(); i++)
		n[i + 1]->SetTemperature(tmps[i]);
}

vector<double> HeatSolver::ThomasMethod(vector<vector<double>>& A, vector<double>& b) const
{
    int row = b.size() - 1;
    vector<double>alph(row);
    vector<double>bet(row);
    vector<double>x(b.size());
    alph[0] = - A[0][1] / A[0][0];
    bet[0] = b[0] / A[0][0];
    for (int i = 1; i < row; i++)
    {
        double a = A[i][0];
        double b1 = A[i][1];
        double c = A[i][2];
        alph[i] = -c / (a * alph[i - 1] + b1);
        bet[i] = (b[i] - a * bet[i - 1]) / (a * alph[i - 1] + b1); 
    }
    x.back() = (b.back() - A.back()[1]*bet.back()) / (A.back()[2] + A.back()[1]*alph.back());
    for (int i = row - 1; i > -1; i--)
        x[i] = alph[i] * x[i+1] + bet[i];
    return x;
}

void visualize(ofstream &file, string filename, string nameplt, int time_end, int t, int point_size) {
	file << "set terminal gif animate delay 2 loop 0 size 1200,900\n";
	file << "set output \'" << nameplt << "\'\n\n";
    file << "set size ratio 0.8\n";
    file << "set cbrange [0:"<< time_end <<"]\n";
    file << "set style line 1 lw 2\n";
	file << "set palette defined ( \\\n    0   \"#000004\", \\\n   20   \"#1b0c41\", \\\n   40   \"#4f0d6c\", \\\n   60   \"#802575\", \\\n   75   \"#b5367a\", \\\n   85   \"#e35933\", \\\n   95   \"#f99912\", \\\n   100   \"#fcffa4\"  \\\n)\n";
	file << "set grid\n\n";
	file << "static_x = 150\nstatic_y = 150\n\n";
	file << "do for [i=0:" << t << ":1] {\n";
	file << "    set title sprintf(\"Время симуляции: \%d\", i) font \",14\"\n";
    file << "    plot \'" << filename << "\' using 2:3:4 index i w points palette pointsize " << point_size << " pt 5 notitle, \\\n         \"+\" using (static_x):(static_y):(100) every ::1::1 w points pt 7 ps 2 lc rgb \"red\" notitle\n}\n\n";
    file << "set output\n";
	file << "system \"start " << nameplt << "\"";
}

void CalculateRelativeError(const string& explicit_file, const string& implicit_file, double h, double timr_sim) {
    ifstream explicit_in(explicit_file);
    ifstream implicit_in(implicit_file);
    
    cout << "\nОтносительная погрешность между явным и неявным методами для h = " << h << " в точке (150, 150):\n";
    cout << "\nВремя\tЯвный (C)\tНеявный (C)\tОтн. погрешность (%)\n";
    
    string line;
    double t, x, y, temp_explicit, temp_implicit;
    map<double, double> temps_explicit; // time -> temperature at (150, 150)
    map<double, double> temps_implicit;
    
    // Поиск ближайшего узла к (150, 150) по первому временному слою
    double target_x = 150.0, target_y = 150.0;
    double best_dist = 1e10;
    double actual_target_x = 150.0, actual_target_y = 150.0;
    
    while (getline(explicit_in, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        if (iss >> t >> x >> y >> temp_explicit) {
            if (t > 0.0) break;
            double d = sqrt(pow(x - target_x, 2) + pow(y - target_y, 2));
            if (d < best_dist) {
                best_dist = d;
                actual_target_x = x;
                actual_target_y = y;
            }
        }
    }
    
    // Считывание температур явного метода в контрольной точке
    explicit_in.clear();
    explicit_in.seekg(0);
    while (getline(explicit_in, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        if (iss >> t >> x >> y >> temp_explicit) {
            if (abs(x - actual_target_x) < 1e-4 && abs(y - actual_target_y) < 1e-4) {
                temps_explicit[t] = temp_explicit;
            }
        }
    }
    
    // Считывание температур неявного метода в контрольной точке
    while (getline(implicit_in, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        if (iss >> t >> x >> y >> temp_implicit) {
            if (abs(x - actual_target_x) < 1e-4 && abs(y - actual_target_y) < 1e-4) {
                temps_implicit[t] = temp_implicit;
            }
        }
    }
    
    // Расчет относительной погрешности для каждого временного шага
    for (double t = 0; t <= timr_sim; t += 1.0) {
        if (temps_explicit.find(t) != temps_explicit.end() && temps_implicit.find(t) != temps_implicit.end()) {
            double abs_error = abs(temps_explicit[t] - temps_implicit[t]);
            double max_val = max(abs(temps_explicit[t]), abs(temps_implicit[t]));
            double rel_error = (max_val > 1e-7) ? (abs_error / max_val * 100.0) : 0.0;
            
            cout << fixed << setprecision(2);
            cout << t << "\t" << temps_explicit[t] << "\t\t" << temps_implicit[t] << "\t\t" << rel_error << "%\n";
        }
    }
    
    explicit_in.close();
    implicit_in.close();
}

#ifndef NO_MAIN
int main(int argc, char* argv[]) // argv[1] - количество потоков, argv[2] - время симуляции
{
	if(argc >= 2){
		num_threads = atoi(argv[1]);
	}

	if(!(num_threads >= 1 && num_threads <= 8)){
		cout << "Количество потоков было утановленно на 1" << endl<< endl;
		num_threads = 1;
	}
	else{
		cout << "Количество потоков было утановленно на " << num_threads << endl << endl;
	}

	double simulationTime = 100.;
	if(argc >= 3 && atof(argv[2]) >= 16. && atof(argv[2]) <= 100.){
		simulationTime = atof(argv[2]);
	}

	char res = 'N';
	if(argc >= 4){
		res = argv[3][0];
	}

	if(res == 'Y' || res == 'y'){
		write_file = true;
		cout << "Запись файлов будет производиться" << endl << endl;
	}
	else{
		cout << "Запись файлов не будет производиться" << endl << endl;
	}

	cout << "Температура 40°C в точке (150,150)" << endl;

	double t0 = omp_get_wtime();
	// Параметры геометрии пластины
	double plateWidth = 500.;
	double plateHeight = 400.;
	double largeHoleRadius = 150.;
	double rectangleWidth = 100.;
	double rectangleX = 155.;
	double rectangleY = 255.;

	// Объявление ГУ
	int leftBoundary = 3;
	int topBoundary = 3;
	int rightBoundary = 3;
	int bottomBoundary = 3;
	int rectangleBoundary = 1;
	int largeHoleBoundary = 3;
	
	// Задание значений шагов h сетки, коэффициента теплопроводности
	double explicitGridStep1 = MORE_STP;
	double explicitGridStep2 = LESS_STP;
	double implicitGridStep1 = MORE_STP;
	double implicitGridStep2 = LESS_STP;
	double timeStep = 1.;
	double thermalConductivity = 200.;
	
	map<string, double> base{{"a", plateWidth / 2}, {"b", plateHeight / 2}, {"h_x", 1/ plateWidth}, {"h_y", 1/ plateHeight}};
	map<string, double> rectangle{{"a", rectangleX}, {"b", rectangleY}, {"h_x", 1 / rectangleWidth}, {"h_y", 1 / rectangleWidth}};
	map<string, double> arc{{"a", plateWidth - largeHoleRadius}, {"b", plateHeight - largeHoleRadius}, {"h_x", 1 / largeHoleRadius}, {"h_y", 1 / largeHoleRadius}};
	
	Plate plate;
	plate.AddShape("Rectangle", rectangle, true, rectangleBoundary);
	plate.AddShape("Arc", arc, true, largeHoleBoundary);
	plate.AddShape("Rectangle", base, false, 1);
	
	HeatSystem explicitSystem1(plate, explicitGridStep1, thermalConductivity);
	explicitSystem1.SetBoundaryConditions(leftBoundary, topBoundary, rightBoundary, bottomBoundary);
	HeatSystem explicitSystem2(plate, explicitGridStep2, thermalConductivity);
	explicitSystem2.SetBoundaryConditions(leftBoundary, topBoundary, rightBoundary, bottomBoundary);

	HeatSystem implicitSystem1(plate, implicitGridStep1, thermalConductivity);
	implicitSystem1.SetBoundaryConditions(leftBoundary, topBoundary, rightBoundary, bottomBoundary);
	HeatSystem implicitSystem2(plate, implicitGridStep2, thermalConductivity);
	implicitSystem2.SetBoundaryConditions(leftBoundary, topBoundary, rightBoundary, bottomBoundary);

	double elapsed = omp_get_wtime() - t0;
	cout << "Инициализация elapsed = " << elapsed << endl << endl;
	t0 = omp_get_wtime();

	HeatSolver solver1("edumma_lab_2025_rk6_64b_antonovaa_lab2_res1.txt", 
					  "edumma_lab_2025_rk6_64b_antonovaa_lab2_res2.txt", 
					  timeStep);
	HeatSolver solver2("edumma_lab_2025_rk6_64b_antonovaa_lab2_res3.txt", 
					  "edumma_lab_2025_rk6_64b_antonovaa_lab2_res4.txt", 
					  timeStep);

	solver1.SolveExplicitMethod(explicitSystem1, simulationTime);
	solver1.SolveImplicitMethod(implicitSystem1, simulationTime);
	solver2.SolveExplicitMethod(explicitSystem2, simulationTime);
	solver2.SolveImplicitMethod(implicitSystem2, simulationTime);
	
	elapsed = omp_get_wtime() - t0;
	cout << "total elapsed = " << elapsed << endl;
	
	if(write_file){
		ofstream script("explicit1.plt");
		visualize(
			script, "edumma_lab_2025_rk6_64b_antonovaa_lab2_res1.txt", "explicit1.gif", 
			(int)(simulationTime), (int)(simulationTime)-1,4);
		script.close();
		system("gnuplot explicit1.plt");

		script.open("implicit1.plt");
		visualize(
			script, "edumma_lab_2025_rk6_64b_antonovaa_lab2_res2.txt", "implicit1.gif", 
			(int)(simulationTime), (int)(simulationTime)-1,4
		);
		script.close();
		system("gnuplot implicit1.plt");

		script.open("explicit2.plt");
		visualize(
			script, "edumma_lab_2025_rk6_64b_antonovaa_lab2_res3.txt", "explicit2.gif", 
			(int)(simulationTime), (int)(simulationTime)-1,2
		);
		script.close();
		system("gnuplot explicit2.plt");

		script.open("implicit2.plt");
		visualize(
			script, "edumma_lab_2025_rk6_64b_antonovaa_lab2_res4.txt", "implicit2.gif", 
			(int)(simulationTime), (int)(simulationTime)-1,2);
		script.close();
		system("gnuplot implicit2.plt");
	}
	
	/*
	cout << "\n\nРезультаты расчета относительной погрешности:\n";
	
	CalculateRelativeError("edumma_lab_2025_rk6_64b_antonovaa_lab2_res1.txt", 
						  "edumma_lab_2025_rk6_64b_antonovaa_lab2_res2.txt", 
						  10, simulationTime);
	
	CalculateRelativeError("edumma_lab_2025_rk6_64b_antonovaa_lab2_res3.txt", 
						  "edumma_lab_2025_rk6_64b_antonovaa_lab2_res4.txt", 
						  5, simulationTime);
	*/
	return 0;
}
#endif