// Manufactured smooth divergence-free no-slip field on the actual MAC grid.
// This verifies the production spatial operator, not a forced time-integrated solve.
#define main lidcavity_cli_main
#include "../src/lid_cavity.cpp"
#undef main

struct Shape { double a, d, dd, ddd; };
static Shape shape(double x) {
    return {0.5*(1.0-std::cos(2*PI*x)), PI*std::sin(2*PI*x),
            2*PI*PI*std::cos(2*PI*x), -4*PI*PI*PI*std::sin(2*PI*x)};
}
static std::pair<double,double> exact_rhs(double x,double y,double nu) {
    const auto a=shape(x), b=shape(y);
    const double u=a.a*b.d, v=-a.d*b.a;
    const double ux=a.d*b.d, uy=a.a*b.dd;
    const double vx=-a.dd*b.a, vy=-a.d*b.d;
    const double px=-PI*std::sin(PI*x)*std::cos(PI*y);
    const double py=-PI*std::cos(PI*x)*std::sin(PI*y);
    return {-u*ux-v*uy-px+nu*(a.dd*b.d+a.a*b.ddd),
            -u*vx-v*vy-py-nu*(a.ddd*b.a+a.d*b.dd)};
}
static double error(int n, const std::string& scheme) {
    Config cfg;
    // Stationary walls; viscosity is independent of the manufactured wall velocity.
    cfg.lid_velocity=0.0;
    constexpr double nu=0.01;
    const double h=1.0/n;
    Field u(n,n+1),v(n+1,n),p(n,n);
    for(int i=0;i<n;++i) for(int j=0;j<=n;++j)
        u(i,j)=shape(j*h).a*shape((i+0.5)*h).d;
    for(int i=0;i<=n;++i) for(int j=0;j<n;++j)
        v(i,j)=-shape((j+0.5)*h).d*shape(i*h).a;
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        p(i,j)=std::cos(PI*(j+0.5)*h)*std::cos(PI*(i+0.5)*h);
    const auto [ru,rv]=momentum_rhs_with_viscosity(u,v,p,nu,scheme,cfg);
    double sum=0; std::size_t count=0;
    for(int i=0;i<n;++i) for(int j=1;j<n;++j) {
        const double e=ru(i,j)-exact_rhs(j*h,(i+0.5)*h,nu).first;
        sum+=e*e; ++count;
    }
    for(int i=1;i<n;++i) for(int j=0;j<n;++j) {
        const double e=rv(i,j)-exact_rhs((j+0.5)*h,i*h,nu).second;
        sum+=e*e; ++count;
    }
    return std::sqrt(sum/static_cast<double>(count));
}
int main() {
    try {
        for(const std::string scheme: {"upwind","central"}) {
            const double e16=error(16,scheme), e32=error(32,scheme), e64=error(64,scheme);
            const double p1=std::log2(e16/e32), p2=std::log2(e32/e64);
            std::cout<<scheme<<" errors "<<e16<<' '<<e32<<' '<<e64
                     <<" observed orders "<<p1<<' '<<p2<<'\n';
            const double minimum=scheme=="central"?1.8:0.8;
            if(!std::isfinite(p1)||!std::isfinite(p2)||p1<minimum||p2<minimum)
                throw std::runtime_error("Manufactured spatial operator order regression: "+scheme);
        }
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
