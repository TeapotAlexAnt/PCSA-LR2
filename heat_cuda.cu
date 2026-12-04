#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <algorithm>

#define NO_MAIN
#include "edumma_lab_2026_rk6_11m_antonovaa_lab1.cpp"

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        return -1.0f; \
    } \
} while (0)

struct DeviceIrregStencil {
    int idx, iL, iR, iD, iU;
    double cC, cL, cR, cD, cU, cConst;
};

struct DeviceLineSeg {
    int offset;       // смещение в плоских массивах seg_nodes / seg_alph / seg_inv_d / d_bet
    int size;         // число внутренних узлов в отрезке
    int f_ref, b_ref; // индексы опорных узлов для ГУ на левом/нижнем и правом/верхнем концах
    double f_const, f_slope;
    double b_const, b_slope;
    double k_front, k_back;
    double a_inner, a_last, inv_d_last;
};

// ===== ЯДРА ЯВНОГО МЕТОДА =====
__global__ void explicitUniformKernel(
    const double* __restrict__ src,
    double* __restrict__ dst,
    const unsigned char* __restrict__ is_uni,
    int nx, int ny,
    double cC_uni, double cX_uni, double cY_uni)
{
    int ix = blockIdx.x * blockDim.x + threadIdx.x;
    int iy = blockIdx.y * blockDim.y + threadIdx.y;
    if (ix >= 1 && ix < nx - 1 && iy >= 1 && iy < ny - 1) {
        int p = iy * nx + ix;
        if (is_uni[p]) {
            dst[p] = cC_uni * src[p]
                   + cX_uni * (src[p - 1] + src[p + 1])
                   + cY_uni * (src[p - nx] + src[p + nx]);
        }
    }
}

__global__ void explicitIrregKernel(
    const double* __restrict__ src,
    double* __restrict__ dst,
    const DeviceIrregStencil* __restrict__ irreg,
    int n_irreg)
{
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < n_irreg) {
        DeviceIrregStencil s = irreg[k];
        dst[s.idx] = s.cConst + s.cC * src[s.idx]
                   + s.cL * src[s.iL] + s.cR * src[s.iR]
                   + s.cD * src[s.iD] + s.cU * src[s.iU];
    }
}

// ===== ЯДРО НЕЯВНОГО МЕТОДА (ПРОГОНКА ТОМАСА ПО НЕЗАВИСИМЫМ ЛИНИЯМ) =====
__global__ void implicitThomasKernel(
    double* __restrict__ T,
    double* __restrict__ bet,
    const DeviceLineSeg* __restrict__ segs,
    const int* __restrict__ seg_nodes,
    const double* __restrict__ seg_alph,
    const double* __restrict__ seg_inv_d,
    int n_segs,
    double inv_dt)
{
    int sid = blockIdx.x * blockDim.x + threadIdx.x;
    if (sid >= n_segs) return;

    DeviceLineSeg seg = segs[sid];
    int off = seg.offset;
    int size = seg.size;
    int row = size - 1;

    double t_front = seg.f_const + seg.f_slope * T[seg.f_ref];
    double t_back  = seg.b_const + seg.b_slope * T[seg.b_ref];

    double r0 = -T[seg_nodes[off]] * inv_dt + seg.k_front * t_front;
    if (row == 0) {
        T[seg_nodes[off]] = (r0 + seg.k_back * t_back) * seg.inv_d_last;
        return;
    }

    // Прямой ход прогонки
    bet[off] = r0 * seg_inv_d[off];
    for (int i = 1; i < row; ++i) {
        double ri = -T[seg_nodes[off + i]] * inv_dt;
        bet[off + i] = (ri - seg.a_inner * bet[off + i - 1]) * seg_inv_d[off + i];
    }
    double r_last = -T[seg_nodes[off + row]] * inv_dt + seg.k_back * t_back;

    // Обратный ход прогонки (запись сразу в T, т.к. отрезки не пересекаются)
    double x_next = (r_last - seg.a_last * bet[off + row - 1]) * seg.inv_d_last;
    T[seg_nodes[off + row]] = x_next;
    for (int i = row - 1; i >= 0; --i) {
        x_next = seg_alph[off + i] * x_next + bet[off + i];
        T[seg_nodes[off + i]] = x_next;
    }
}

// Общая инициализация геометрии пластины
static void init_plate(Plate& plate) {
    double plateWidth = 500., plateHeight = 400.;
    double largeHoleRadius = 150., rectangleWidth = 100.;
    double rectangleX = 155., rectangleY = 255.;
    map<string, double> base{{"a", plateWidth / 2}, {"b", plateHeight / 2}, {"h_x", 1 / plateWidth}, {"h_y", 1 / plateHeight}};
    map<string, double> rectangle{{"a", rectangleX}, {"b", rectangleY}, {"h_x", 1 / rectangleWidth}, {"h_y", 1 / rectangleWidth}};
    map<string, double> arc{{"a", plateWidth - largeHoleRadius}, {"b", plateHeight - largeHoleRadius}, {"h_x", 1 / largeHoleRadius}, {"h_y", 1 / largeHoleRadius}};
    plate.AddShape("Rectangle", rectangle, true, 1);
    plate.AddShape("Arc", arc, true, 3);
    plate.AddShape("Rectangle", base, false, 1);
}

// Разложение граничного узла nb->T() = out_const + out_slope * T[out_ref]
static void decompose_boundary(
    GridNode* nb, int fallback_ref,
    const std::unordered_map<GridNode*, int>& node_2d,
    double& out_const, double& out_slope, int& out_ref)
{
    out_const = nb->T();
    out_slope = 0.0;
    out_ref = fallback_ref;
    GridNode* cands[4] = {nb->l(), nb->r(), nb->u(), nb->d()};
    for (GridNode* cand : cands) {
        if (cand && !cand->IsBoundaryNode()) {
            cand->SetTemperature(1.0);
            double slope = nb->T() - out_const;
            cand->SetTemperature(0.0);
            if (slope != 0.0) {
                out_slope = slope;
                out_ref = node_2d.at(cand);
                return;
            }
        }
    }
}

extern "C" void get_grid_dims(double h, int* out_nx, int* out_ny) {
    *out_nx = static_cast<int>(std::llround(500.0 / h)) + 2;
    *out_ny = static_cast<int>(std::llround(400.0 / h)) + 2;
}

// ===== 1. ЯВНЫЙ МЕТОД НА CUDA =====
extern "C" float solve_heat_explicit_cuda(
    double h, int n_steps, double dt,
    double* out_field, double* out_curve,
    int* out_t40, int* out_n_sub, float* out_kernel_ms)
{
    Plate plate;
    init_plate(plate);
    HeatSystem sys(plate, h, 200.0);
    sys.SetBoundaryConditions(3, 3, 3, 3);

    std::vector<GridNode*> interior_nodes;
    GridNode* target_node = nullptr;
    double min_dist = 1e10;
    for (auto& line : sys.Nodes()) {
        for (auto node : line) {
            double d = std::hypot(node->X() - 150.0, node->Y() - 150.0);
            if (d < min_dist) { min_dist = d; target_node = node; }
            if (!node->IsBoundaryNode()) interior_nodes.push_back(node);
        }
    }

    int nx = 0, ny = 0;
    get_grid_dims(h, &nx, &ny);
    int total_cells = nx * ny;

    std::unordered_map<GridNode*, int> node_2d;
    node_2d.reserve(interior_nodes.size() * 2);
    std::vector<double> h_T(total_cells, 0.0);
    std::vector<unsigned char> h_inside(total_cells, 0);
    for (auto node : interior_nodes) {
        int ix = static_cast<int>(std::llround(node->X() / h));
        int iy = static_cast<int>(std::llround(node->Y() / h));
        int idx = iy * nx + ix;
        node_2d[node] = idx;
        h_T[idx] = node->T();
        h_inside[idx] = 1;
        node->SetTemperature(0.0);
    }

    double a_x = sys.a1(), a_y = sys.a2();
    double min_dt = 1e9;
    for (auto node : interior_nodes) {
        double hL = node->Dist(node->l()), hR = node->Dist(node->r());
        double hD = node->Dist(node->d()), hU = node->Dist(node->u());
        double dt_local = 1.0 / (2.0 * a_x / (hL * hR) + 2.0 * a_y / (hD * hU));
        if (dt_local < min_dt) min_dt = dt_local;
    }
    int n_sub = std::max(1, static_cast<int>(std::ceil(dt / (min_dt * 0.9))));
    double dt_sub = dt / n_sub;
    *out_n_sub = n_sub;

    double cX_uni = dt_sub * a_x / (h * h);
    double cY_uni = dt_sub * a_y / (h * h);
    double cC_uni = 1.0 - 2.0 * cX_uni - 2.0 * cY_uni;

    auto resolve_neighbor = [&](GridNode* nb, int self_idx, double coeff,
                                int& out_idx, double& out_w, double& cC, double& cConst) {
        if (!nb->IsBoundaryNode()) {
            out_idx = node_2d[nb];
            out_w = coeff;
            return;
        }
        double b0 = 0.0, slope = 0.0;
        int ref = self_idx;
        decompose_boundary(nb, self_idx, node_2d, b0, slope, ref);
        cConst += coeff * b0;
        if (slope != 0.0 && ref == self_idx) {
            cC += coeff * slope;
            out_idx = self_idx; out_w = 0.0;
        } else if (slope != 0.0) {
            out_idx = ref; out_w = coeff * slope;
        } else {
            out_idx = self_idx; out_w = 0.0;
        }
    };

    std::vector<unsigned char> h_is_uni(total_cells, 0);
    std::vector<DeviceIrregStencil> h_irreg;
    for (auto node : interior_nodes) {
        int idx = node_2d[node];
        double hL = node->Dist(node->l()), hR = node->Dist(node->r());
        double hD = node->Dist(node->d()), hU = node->Dist(node->u());
        double cL = dt_sub * a_x * 2.0 / (hL * (hL + hR));
        double cR = dt_sub * a_x * 2.0 / (hR * (hL + hR));
        double cD = dt_sub * a_y * 2.0 / (hD * (hD + hU));
        double cU = dt_sub * a_y * 2.0 / (hU * (hD + hU));
        double cC = 1.0 - (cL + cR + cD + cU), cConst = 0.0;

        DeviceIrregStencil s{};
        s.idx = idx;
        resolve_neighbor(node->l(), idx, cL, s.iL, s.cL, cC, cConst);
        resolve_neighbor(node->r(), idx, cR, s.iR, s.cR, cC, cConst);
        resolve_neighbor(node->d(), idx, cD, s.iD, s.cD, cC, cConst);
        resolve_neighbor(node->u(), idx, cU, s.iU, s.cU, cC, cConst);
        s.cC = cC; s.cConst = cConst;

        bool is_uni = (s.iL == idx - 1 && s.iR == idx + 1 && s.iD == idx - nx && s.iU == idx + nx &&
                       s.cConst == 0.0 &&
                       std::abs(s.cL - cX_uni) < 1e-13 && std::abs(s.cR - cX_uni) < 1e-13 &&
                       std::abs(s.cD - cY_uni) < 1e-13 && std::abs(s.cU - cY_uni) < 1e-13 &&
                       std::abs(s.cC - cC_uni) < 1e-13);
        if (is_uni) h_is_uni[idx] = 1;
        else h_irreg.push_back(s);
    }

    int target_idx = (target_node && !target_node->IsBoundaryNode()) ? node_2d[target_node] : -1;
    int n_irreg = static_cast<int>(h_irreg.size());

    double *d_curr = nullptr, *d_next = nullptr;
    unsigned char* d_is_uni = nullptr;
    DeviceIrregStencil* d_irreg = nullptr;

    CUDA_CHECK(cudaMalloc(&d_curr, total_cells * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_next, total_cells * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_is_uni, total_cells * sizeof(unsigned char)));
    CUDA_CHECK(cudaMalloc(&d_irreg, std::max(1, n_irreg) * sizeof(DeviceIrregStencil)));

    cudaEvent_t ev_ts, ev_te, ev_ks, ev_ke;
    cudaEventCreate(&ev_ts); cudaEventCreate(&ev_te);
    cudaEventCreate(&ev_ks); cudaEventCreate(&ev_ke);

    cudaEventRecord(ev_ts, 0);
    CUDA_CHECK(cudaMemcpy(d_curr, h_T.data(), total_cells * sizeof(double), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemset(d_next, 0, total_cells * sizeof(double)));
    CUDA_CHECK(cudaMemcpy(d_is_uni, h_is_uni.data(), total_cells * sizeof(unsigned char), cudaMemcpyHostToDevice));
    if (n_irreg > 0) CUDA_CHECK(cudaMemcpy(d_irreg, h_irreg.data(), n_irreg * sizeof(DeviceIrregStencil), cudaMemcpyHostToDevice));

    dim3 block2D(16, 16);
    dim3 grid2D((nx + block2D.x - 1) / block2D.x, (ny + block2D.y - 1) / block2D.y);
    int block1D = 256, grid1D = (n_irreg + block1D - 1) / block1D;

    *out_t40 = -1;
    float total_kernel_ms = 0.0f;
    for (int step = 0; step < n_steps; ++step) {
        cudaEventRecord(ev_ks, 0);
        for (int sub = 0; sub < n_sub; ++sub) {
            explicitUniformKernel<<<grid2D, block2D>>>(d_curr, d_next, d_is_uni, nx, ny, cC_uni, cX_uni, cY_uni);
            if (n_irreg > 0) explicitIrregKernel<<<grid1D, block1D>>>(d_curr, d_next, d_irreg, n_irreg);
            std::swap(d_curr, d_next);
        }
        cudaEventRecord(ev_ke, 0);
        cudaEventSynchronize(ev_ke);
        float step_ms = 0.0f;
        cudaEventElapsedTime(&step_ms, ev_ks, ev_ke);
        total_kernel_ms += step_ms;

        double t_val = 0.0;
        if (target_idx >= 0) CUDA_CHECK(cudaMemcpy(&t_val, d_curr + target_idx, sizeof(double), cudaMemcpyDeviceToHost));
        out_curve[step] = t_val;
        if (*out_t40 < 0 && t_val >= 40.0) *out_t40 = step;
    }

    CUDA_CHECK(cudaMemcpy(h_T.data(), d_curr, total_cells * sizeof(double), cudaMemcpyDeviceToHost));
    cudaEventRecord(ev_te, 0);
    cudaEventSynchronize(ev_te);

    float total_gpu_ms = 0.0f;
    cudaEventElapsedTime(&total_gpu_ms, ev_ts, ev_te);
    *out_kernel_ms = total_kernel_ms;

    for (int i = 0; i < total_cells; ++i) out_field[i] = h_inside[i] ? h_T[i] : NAN;

    cudaEventDestroy(ev_ts); cudaEventDestroy(ev_te);
    cudaEventDestroy(ev_ks); cudaEventDestroy(ev_ke);
    cudaFree(d_curr); cudaFree(d_next); cudaFree(d_is_uni); cudaFree(d_irreg);
    return total_gpu_ms;
}

// ===== 2. НЕЯВНЫЙ МЕТОД (ПРОДОЛЬНО-ПОПЕРЕЧНАЯ ПРОГОНКА) НА CUDA =====
extern "C" float solve_heat_implicit_cuda(
    double h, int n_steps, double dt,
    double* out_field, double* out_curve,
    int* out_t40, float* out_kernel_ms)
{
    Plate plate;
    init_plate(plate);
    HeatSystem sys(plate, h, 200.0);
    sys.SetBoundaryConditions(3, 3, 3, 3);

    std::vector<GridNode*> interior_nodes;
    GridNode* target_node = nullptr;
    double min_dist = 1e10;
    for (auto& line : sys.Nodes()) {
        for (auto node : line) {
            double d = std::hypot(node->X() - 150.0, node->Y() - 150.0);
            if (d < min_dist) { min_dist = d; target_node = node; }
            if (!node->IsBoundaryNode()) interior_nodes.push_back(node);
        }
    }

    int nx = 0, ny = 0;
    get_grid_dims(h, &nx, &ny);
    int total_cells = nx * ny;

    std::unordered_map<GridNode*, int> node_2d;
    node_2d.reserve(interior_nodes.size() * 2);
    std::vector<double> h_T(total_cells, 0.0);
    std::vector<unsigned char> h_inside(total_cells, 0);
    for (auto node : interior_nodes) {
        int ix = static_cast<int>(std::llround(node->X() / h));
        int iy = static_cast<int>(std::llround(node->Y() / h));
        int idx = iy * nx + ix;
        node_2d[node] = idx;
        h_T[idx] = node->T();
        h_inside[idx] = 1;
        node->SetTemperature(0.0);
    }

    double h2 = h * h, a1 = sys.a1(), inv_dt = 1.0 / dt;
    double val1 = a1 / h2, val2 = -(2.0 * a1) / h2 - inv_dt;

    auto pack_segments = [&](bool along_x,
                             std::vector<DeviceLineSeg>& segs,
                             std::vector<int>& flat_nodes,
                             std::vector<double>& flat_alph,
                             std::vector<double>& flat_inv_d) {
        auto add_seg = [&](const std::vector<GridNode*>& n) {
            if (n.size() <= 2) return;
            DeviceLineSeg seg{};
            seg.offset = static_cast<int>(flat_nodes.size());
            seg.size = static_cast<int>(n.size()) - 2;
            int first_idx = node_2d.at(n[1]);
            int last_idx  = node_2d.at(n[n.size() - 2]);

            decompose_boundary(n.front(), first_idx, node_2d, seg.f_const, seg.f_slope, seg.f_ref);
            decompose_boundary(n.back(),  last_idx,  node_2d, seg.b_const, seg.b_slope, seg.b_ref);

            double mu1 = n.front()->Dist(n[1]) / h;
            double mu2 = n.back()->Dist(n[n.size() - 2]) / h;
            seg.k_front = -(2.0 * a1) / (mu1 * (mu1 + 1.0) * h2);
            seg.k_back  = -(2.0 * a1) / (mu2 * (mu2 + 1.0) * h2);
            seg.a_inner = val1;

            double a00 = -(2.0 * a1) / (mu1 * h2) - inv_dt;
            double a01 =  (2.0 * a1) / ((mu1 + 1.0) * h2);
            double al1 =  (2.0 * a1) / ((mu2 + 1.0) * h2);
            double al2 = -(2.0 * a1) / (mu2 * h2) - inv_dt;
            seg.a_last = al1;

            for (int i = 0; i < seg.size; ++i) {
                flat_nodes.push_back(node_2d.at(n[i + 1]));
                flat_alph.push_back(0.0);
                flat_inv_d.push_back(0.0);
            }
            int row = seg.size - 1;
            if (row > 0) {
                flat_inv_d[seg.offset] = 1.0 / a00;
                flat_alph[seg.offset]  = -a01 * flat_inv_d[seg.offset];
                for (int i = 1; i < row; ++i) {
                    double d = val1 * flat_alph[seg.offset + i - 1] + val2;
                    flat_inv_d[seg.offset + i] = 1.0 / d;
                    flat_alph[seg.offset + i]  = -val1 * flat_inv_d[seg.offset + i];
                }
                seg.inv_d_last = 1.0 / (al2 + al1 * flat_alph[seg.offset + row - 1]);
            } else {
                seg.inv_d_last = 1.0 / a00;
            }
            segs.push_back(seg);
        };

        if (along_x) {
            int nlines = static_cast<int>(sys.LineX().size());
            for (int i = 1; i < nlines - 1; ++i) {
                std::vector<GridNode*> buf;
                GridNode* cur = sys.LineX()[i];
                while (cur) {
                    buf.push_back(cur);
                    if (cur->r() && cur->r()->X() - cur->X() > h) { add_seg(buf); buf.clear(); }
                    cur = cur->r();
                }
                add_seg(buf);
            }
        } else {
            int nlines = static_cast<int>(sys.LineY().size());
            for (int i = 1; i < nlines - 1; ++i) {
                std::vector<GridNode*> buf;
                GridNode* cur = sys.LineY()[i];
                while (cur) {
                    buf.push_back(cur);
                    if (cur->u() && cur->u()->Y() - cur->Y() > h) { add_seg(buf); buf.clear(); }
                    cur = cur->u();
                }
                add_seg(buf);
            }
        }
    };

    std::vector<DeviceLineSeg> x_segs, y_segs;
    std::vector<int> x_nodes, y_nodes;
    std::vector<double> x_alph, x_invd, y_alph, y_invd;
    pack_segments(true,  x_segs, x_nodes, x_alph, x_invd);
    pack_segments(false, y_segs, y_nodes, y_alph, y_invd);

    int nx_segs = static_cast<int>(x_segs.size()), ny_segs = static_cast<int>(y_segs.size());
    size_t max_flat = std::max(x_nodes.size(), y_nodes.size());
    int target_idx = (target_node && !target_node->IsBoundaryNode()) ? node_2d[target_node] : -1;

    double *d_T = nullptr, *d_bet = nullptr;
    DeviceLineSeg *d_xsegs = nullptr, *d_ysegs = nullptr;
    int *d_xnodes = nullptr, *d_ynodes = nullptr;
    double *d_xalph = nullptr, *d_xinvd = nullptr, *d_yalph = nullptr, *d_yinvd = nullptr;

    CUDA_CHECK(cudaMalloc(&d_T, total_cells * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_bet, std::max<size_t>(1, max_flat) * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_xsegs,  std::max(1, nx_segs) * sizeof(DeviceLineSeg)));
    CUDA_CHECK(cudaMalloc(&d_ysegs,  std::max(1, ny_segs) * sizeof(DeviceLineSeg)));
    CUDA_CHECK(cudaMalloc(&d_xnodes, std::max<size_t>(1, x_nodes.size()) * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_ynodes, std::max<size_t>(1, y_nodes.size()) * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_xalph,  std::max<size_t>(1, x_alph.size())  * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_xinvd,  std::max<size_t>(1, x_invd.size())  * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_yalph,  std::max<size_t>(1, y_alph.size())  * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_yinvd,  std::max<size_t>(1, y_invd.size())  * sizeof(double)));

    cudaEvent_t ev_ts, ev_te, ev_ks, ev_ke;
    cudaEventCreate(&ev_ts); cudaEventCreate(&ev_te);
    cudaEventCreate(&ev_ks); cudaEventCreate(&ev_ke);

    cudaEventRecord(ev_ts, 0);
    CUDA_CHECK(cudaMemcpy(d_T, h_T.data(), total_cells * sizeof(double), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_xsegs,  x_segs.data(),  nx_segs * sizeof(DeviceLineSeg), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_ysegs,  y_segs.data(),  ny_segs * sizeof(DeviceLineSeg), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_xnodes, x_nodes.data(), x_nodes.size() * sizeof(int),    cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_ynodes, y_nodes.data(), y_nodes.size() * sizeof(int),    cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_xalph,  x_alph.data(),  x_alph.size()  * sizeof(double), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_xinvd,  x_invd.data(),  x_invd.size()  * sizeof(double), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_yalph,  y_alph.data(),  y_alph.size()  * sizeof(double), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_yinvd,  y_invd.data(),  y_invd.size()  * sizeof(double), cudaMemcpyHostToDevice));

    int blk = 128;
    int gx = (nx_segs + blk - 1) / blk;
    int gy = (ny_segs + blk - 1) / blk;

    *out_t40 = -1;
    float total_kernel_ms = 0.0f;
    for (int step = 0; step < n_steps; ++step) {
        cudaEventRecord(ev_ks, 0);
        implicitThomasKernel<<<gx, blk>>>(d_T, d_bet, d_xsegs, d_xnodes, d_xalph, d_xinvd, nx_segs, inv_dt);
        implicitThomasKernel<<<gy, blk>>>(d_T, d_bet, d_ysegs, d_ynodes, d_yalph, d_yinvd, ny_segs, inv_dt);
        cudaEventRecord(ev_ke, 0);
        cudaEventSynchronize(ev_ke);
        float step_ms = 0.0f;
        cudaEventElapsedTime(&step_ms, ev_ks, ev_ke);
        total_kernel_ms += step_ms;

        double t_val = 0.0;
        if (target_idx >= 0) CUDA_CHECK(cudaMemcpy(&t_val, d_T + target_idx, sizeof(double), cudaMemcpyDeviceToHost));
        out_curve[step] = t_val;
        if (*out_t40 < 0 && t_val >= 40.0) *out_t40 = step;
    }

    CUDA_CHECK(cudaMemcpy(h_T.data(), d_T, total_cells * sizeof(double), cudaMemcpyDeviceToHost));
    cudaEventRecord(ev_te, 0);
    cudaEventSynchronize(ev_te);

    float total_gpu_ms = 0.0f;
    cudaEventElapsedTime(&total_gpu_ms, ev_ts, ev_te);
    *out_kernel_ms = total_kernel_ms;

    for (int i = 0; i < total_cells; ++i) out_field[i] = h_inside[i] ? h_T[i] : NAN;

    cudaEventDestroy(ev_ts); cudaEventDestroy(ev_te);
    cudaEventDestroy(ev_ks); cudaEventDestroy(ev_ke);
    cudaFree(d_T); cudaFree(d_bet);
    cudaFree(d_xsegs); cudaFree(d_ysegs);
    cudaFree(d_xnodes); cudaFree(d_ynodes);
    cudaFree(d_xalph); cudaFree(d_xinvd);
    cudaFree(d_yalph); cudaFree(d_yinvd);
    return total_gpu_ms;
}