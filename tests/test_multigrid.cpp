// Independent discrete Neumann eigenmode, tested through the actual pressure solver.
#define main lidcavity_cli_main
#include "../src/lid_cavity.cpp"
#undef main

int main() {
    try {
        Config cfg;
        cfg.poisson_max_iterations=100;
        cfg.poisson_relative_tolerance=1e-10;
        cfg.poisson_absolute_tolerance=1e-11;
        for(int n: {16,32,64,128}) {
            const double h=1.0/n;
            Field exact(n,n),rhs(n,n);
            const double eigenvalue=-8.0*std::pow(std::sin(PI/(2*n)),2)/(h*h);
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
                exact(i,j)=std::cos(PI*(i+0.5)*h)*std::cos(PI*(j+0.5)*h);
                rhs(i,j)=eigenvalue*exact(i,j);
            }
            auto [p,info]=solve_pressure_poisson(rhs,h,"MG",cfg);
            double error=0;
            for(std::size_t k=0;k<p.values.size();++k)
                error=std::max(error,std::abs(p.values[k]-exact.values[k]));
            const double mean=std::accumulate(p.values.begin(),p.values.end(),0.0)/static_cast<double>(p.values.size());
            std::cout<<"N="<<n<<" cycles="<<info.iterations<<" error="<<error
                     <<" relative residual="<<info.relative_residual<<'\n';
            if(!info.converged||!all_finite(p)||error>1e-8||std::abs(mean)>1e-12
               ||info.relative_residual>1e-9)
                throw std::runtime_error("Multigrid manufactured eigenmode regression failed");
        }
        // Projection consistency: subtract the gradient of the computed
        // pressure from a discrete gradient field and check continuity.
        constexpr int n=32;
        const double h=1.0/n;
        Field p(n,n),u(n,n+1),v(n+1,n);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            p(i,j)=std::cos(PI*(i+0.5)*h)*std::cos(PI*(j+0.5)*h);
        for(int i=0;i<n;++i) for(int j=1;j<n;++j)
            u(i,j)=(p(i,j)-p(i,j-1))/h;
        for(int i=1;i<n;++i) for(int j=0;j<n;++j)
            v(i,j)=(p(i,j)-p(i-1,j))/h;
        auto [correction,info]=solve_pressure_poisson(divergence(u,v,h,h,n),h,"MG",cfg);
        for(int i=0;i<n;++i) for(int j=1;j<n;++j)
            u(i,j)-=(correction(i,j)-correction(i,j-1))/h;
        for(int i=1;i<n;++i) for(int j=0;j<n;++j)
            v(i,j)-=(correction(i,j)-correction(i-1,j))/h;
        if(!info.converged||maximum_absolute(divergence(u,v,h,h,n))>1e-8)
            throw std::runtime_error("Multigrid projection regression failed");
        if(mg_grid_supported(17)||!mg_grid_supported(24))
            throw std::runtime_error("Multigrid grid support regression failed");
        return 0;
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
