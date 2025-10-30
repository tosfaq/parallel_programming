#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static constexpr double a_sq = 1.0;

static inline size_t idx3(size_t i, size_t j, size_t k, size_t Ny, size_t Nz) {
    return (i * Ny + j) * Nz + k;
}

double u_analytical(double L_x, double L_y, double L_z, double a_t,
                    double x, double y, double z, double t) {
    return std::sin(2.0*M_PI/L_x * x)
         * std::sin(4.0*M_PI/L_y * y)
         * std::sin(6.0*M_PI/L_z * z)
         * std::cos(a_t * t);
}

static std::pair<int,int> choose_grid(int num_threads) {
    int best_r = 1, best_c = num_threads;
    int root = (int)std::floor(std::sqrt((double)num_threads));
    for (int r = root; r >= 1; --r) {
        if (num_threads % r == 0) {
            best_r = r;
            best_c = num_threads / r;
            break;
        }
    }
    return std::make_pair(best_r, best_c);
}

int main(int argc, char* argv[]) {
    if (argc != 7) {
        std::cerr << "Usage: " << argv[0]
                  << " <num_threads> <N> <max_time_steps> <L_x> <L_y> <L_z>\n"
                  << "N — number of sections for every axis; number of nodes will be N+1\n";
        return 1;
    }

    int num_threads = 1;
    size_t N = 0;
    int max_steps = 0;
    double L_x = 0, L_y = 0, L_z = 0;

    try {
        num_threads = std::stoi(std::string(argv[1]));
        N           = static_cast<size_t>(std::stoul(std::string(argv[2])));
        max_steps   = std::stoi(std::string(argv[3]));
        L_x         = std::stod(std::string(argv[4]));
        L_y         = std::stod(std::string(argv[5]));
        L_z         = std::stod(std::string(argv[6]));
    } catch (const std::exception& e) {
        std::cerr << "Invalid arguments: " << e.what() << "\n";
        return 1;
    }

    if (N < 2 || max_steps < 1 || L_x <= 0 || L_y <= 0 || L_z <= 0 || num_threads < 1) {
        std::cerr << "Constraints: N>=2, max_time_steps>=1, L_x,L_y,L_z>0, num_threads>=1\n";
        return 1;
    }

    // N+1 узел по каждой оси, шаги h = L/N
    const size_t Nx = N + 1, Ny = N + 1, Nz = N + 1;

    const double hx = L_x / (double)N;
    const double hy = L_y / (double)N;
    const double hz = L_z / (double)N;

    const double inv_hx2 = 1.0 / (hx*hx);
    const double inv_hy2 = 1.0 / (hy*hy);
    const double inv_hz2 = 1.0 / (hz*hz);

    const double a   = std::sqrt(a_sq);
    const double a_t = std::sqrt(4.0/(L_x*L_x) + 16.0/(L_y*L_y) + 36.0/(L_z*L_z));

    // CFL-ограничение для явной схемы
    const double dt    = 0.9 / ( a * std::sqrt(inv_hx2 + inv_hy2 + inv_hz2) );
    const double alpha = a_sq * dt * dt;

    const size_t total = Nx*Ny*Nz;
    std::vector<double> u_prev(total), u_cur(total), u_next(total);

    // реализуем соседей модулем (0..N): im = (i+N)%(N+1), ip = (i+1)%(N+1), соотв. условиям (7)–(9) при периодичности
    std::vector<int> im_x(Nx), ip_x(Nx), im_y(Ny), ip_y(Ny), im_z(Nz), ip_z(Nz);
    for (size_t i=0; i<Nx; ++i){ im_x[i]=(int)((i+N)%Nx); ip_x[i]=(int)((i+1)%Nx); }
    for (size_t j=0; j<Ny; ++j){ im_y[j]=(int)((j+N)%Ny); ip_y[j]=(int)((j+1)%Ny); }
    for (size_t k=0; k<Nz; ++k){ im_z[k]=(int)((k+N)%Nz); ip_z[k]=(int)((k+1)%Nz); }

    // инициализация по (2): u|_{t=0} = \phi(x,y,z) = u_analytical(..., t=0)
    for (size_t i=0;i<Nx;++i){
        const double x=i*hx;
        for (size_t j=0;j<Ny;++j){
            const double y=j*hy;
            for (size_t k=0;k<Nz;++k){
                const double z=k*hz;
                u_prev[idx3(i,j,k,Ny,Nz)] = u_analytical(L_x,L_y,L_z,a_t,x,y,z,0.0);
            }
        }
    }

    omp_set_num_threads(num_threads);
    auto grid = choose_grid(num_threads);
    const int n_rows = grid.first, n_cols = grid.second;
    const int Bx = (int)(Nx / (size_t)n_rows);
    const int By = (int)(Ny / (size_t)n_cols);

    double global_max_err = 0.0;
    double step_max_err   = 0.0;

    double t_start = omp_get_wtime();

    // первый шаг по времени по формулам (10)–(12):
    // u^1 = u^0 + (a^2 * dt^2 / 2) * lap_h(\phi(x_i,y_j,z_k)), при u_t|_{t=0}=0
    #pragma omp parallel default(none) \
        shared(Nx,Ny,Nz,im_x,ip_x,im_y,ip_y,im_z,ip_z,inv_hx2,inv_hy2,inv_hz2,alpha,u_prev,u_cur,u_next,L_x,L_y,L_z,a_t,hx,hy,hz,dt,n_rows,n_cols,Bx,By,global_max_err,max_steps,step_max_err) \
        firstprivate(a)
    {
        #pragma omp single
        { step_max_err = 0.0; }

        #pragma omp for collapse(2) schedule(static) reduction(max:step_max_err)
        for (int bi=0; bi<n_rows; ++bi) for (int bj=0; bj<n_cols; ++bj) {
            int i_begin=bi*Bx, i_end=(bi==n_rows-1)?(int)Nx-1:(i_begin+Bx-1);
            int j_begin=bj*By, j_end=(bj==n_cols-1)?(int)Ny-1:(j_begin+By-1);

            for (int i=i_begin;i<=i_end;++i){
                const int im=im_x[i], ip=ip_x[i]; const double x=i*hx;
                for (int j=j_begin;j<=j_end;++j){
                    const int jm=im_y[j], jp=ip_y[j]; const double y=j*hy;
                    for (int k=0;k<(int)Nz;++k){
                        const int km=im_z[k], kp=ip_z[k]; const double z=k*hz;

                        const size_t c = idx3(i,j,k,Ny,Nz);
                        const size_t xm= idx3(im,j,k,Ny,Nz), xp=idx3(ip,j,k,Ny,Nz);
                        const size_t ym= idx3(i,jm,k,Ny,Nz), yp=idx3(i,jp,k,Ny,Nz);
                        const size_t zm= idx3(i,j,km,Ny,Nz), zp=idx3(i,j,kp,Ny,Nz);

                        const double u0 = u_prev[c];
                        const double lap = (u_prev[xp]-2.0*u0+u_prev[xm])*inv_hx2
                                         + (u_prev[yp]-2.0*u0+u_prev[ym])*inv_hy2
                                         + (u_prev[zp]-2.0*u0+u_prev[zm])*inv_hz2;

                        const double u1 = u0 + 0.5*alpha*lap; // (12) при a^2=1
                        u_cur[c] = u1;

                        const double uex = u_analytical(L_x,L_y,L_z,a_t,x,y,z,dt);
                        const double err = std::fabs(u1 - uex);
                        if (err > step_max_err) {
                            step_max_err = err;
                        }
                    }
                }
            }
        }

        #pragma omp single
        { if (step_max_err > global_max_err) global_max_err = step_max_err; }

        // основной шаг по времени: u^{n+1} = 2u^n - u^{n-1} + a^2 * dt^2 * lap_h(u^n)
        for (int n=1; n<max_steps; ++n){
            const double t_next = (n+1)*dt;

            #pragma omp single
            { step_max_err = 0.0; }

            #pragma omp for collapse(2) schedule(static) reduction(max:step_max_err)
            for (int bi=0; bi<n_rows; ++bi) for (int bj=0; bj<n_cols; ++bj) {
                int i_begin=bi*Bx, i_end=(bi==n_rows-1)?(int)Nx-1:(i_begin+Bx-1);
                int j_begin=bj*By, j_end=(bj==n_cols-1)?(int)Ny-1:(j_begin+By-1);

                for (int i=i_begin;i<=i_end;++i){
                    const int im=im_x[i], ip=ip_x[i]; const double x=i*hx;
                    for (int j=j_begin;j<=j_end;++j){
                        const int jm=im_y[j], jp=ip_y[j]; const double y=j*hy;
                        for (int k=0;k<(int)Nz;++k){
                            const int km=im_z[k], kp=ip_z[k]; const double z=k*hz;

                            const size_t c = idx3(i,j,k,Ny,Nz);
                            const size_t xm= idx3(im,j,k,Ny,Nz), xp=idx3(ip,j,k,Ny,Nz);
                            const size_t ym= idx3(i,jm,k,Ny,Nz), yp=idx3(i,jp,k,Ny,Nz);
                            const size_t zm= idx3(i,j,km,Ny,Nz), zp=idx3(i,j,kp,Ny,Nz);

                            const double uc  = u_cur[c];
                            const double lap = (u_cur[xp]-2.0*uc+u_cur[xm])*inv_hx2
                                             + (u_cur[yp]-2.0*uc+u_cur[ym])*inv_hy2
                                             + (u_cur[zp]-2.0*uc+u_cur[zm])*inv_hz2;

                            const double un = 2.0*uc - u_prev[c] + alpha*lap;
                            u_next[c] = un;

                            const double uex = u_analytical(L_x,L_y,L_z,a_t,x,y,z,t_next);
                            const double err = std::fabs(un - uex);
                            if (err > step_max_err) step_max_err = err;
                        }
                    }
                }
            }

            #pragma omp single
            {
                if (step_max_err > global_max_err) global_max_err = step_max_err;
                u_prev.swap(u_cur);
                u_cur.swap(u_next);
            }
        }
    }

    double t_end = omp_get_wtime();
    double elapsed = t_end - t_start;

    std::cout.setf(std::ios::fixed); std::cout.precision(6);
    std::cout << "Grid (nodes): " << Nx << "x" << Ny << "x" << Nz
              << "  (N=" << N << ", i=0..N)\n";
    std::cout << "hx=" << hx << " hy=" << hy << " hz=" << hz
              << "  dt=" << dt << "  steps=" << max_steps << "\n";
    std::cout << "tiles=" << n_rows << "x" << n_cols << "\n";
    std::cout.unsetf(std::ios::floatfield);
    std::cout.setf(std::ios::scientific);
    std::cout << "Max abs error on time range [0," << (max_steps*dt) << "] = " << global_max_err << "\n";
    std::cout.unsetf(std::ios::floatfield);
    std::cout.unsetf(std::ios::scientific);
    std::cout << "Elapsed wall time = " << elapsed << " s\n";

    return 0;
}
