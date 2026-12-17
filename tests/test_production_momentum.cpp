// Transitional white-box test of the production operator, without duplicating its stencil.
// Extract the operator into a library before expanding the manufactured-solution suite.
#define main lidcavity_cli_main
#include "../src/lid_cavity.cpp"
#undef main

static void expect_near(double actual, double expected, const char* message) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-10) {
        throw std::runtime_error(std::string(message) + ": got " + std::to_string(actual)
                                 + ", expected " + std::to_string(expected));
    }
}

int main() {
    try {
        constexpr int n = 16;
        constexpr int re = 100;
        Config cfg;
        const double h = cfg.length / n;
        const double nu = cfg.lid_velocity * cfg.length / re;
        Field u(n, n+1), v(n+1, n), p(n, n);
        for (const std::string scheme : {"upwind", "central"}) {
            // At rest with a moving lid, only the uppermost tangential u faces
            // receive viscous acceleration from the no-slip ghost value.
            auto [ru, rv] = momentum_rhs(u, v, p, re, scheme, cfg);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j <= n; ++j) {
                    const double expected = (i == n-1 && j > 0 && j < n)
                        ? 2.0 * nu * cfg.lid_velocity / (h*h) : 0.0;
                    expect_near(ru(i,j), expected, "moving lid diffusion");
                }
            }
            for (double value : rv.values) expect_near(value, 0.0, "zero v acceleration");
            // Constant analytic pressure gradient and pressure-gauge invariance.
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    p(i,j) = 7.0 + 0.5*(j+0.5)*h - 0.25*(i+0.5)*h;
            auto [gu, gv] = momentum_rhs(u, v, p, re, scheme, cfg);
            for (int i = 0; i < n; ++i)
                for (int j = 1; j < n; ++j)
                    expect_near(gu(i,j), ru(i,j)-0.5, "x pressure gradient");
            for (int i = 1; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    expect_near(gv(i,j), 0.25, "y pressure gradient");
            for (double& value : p.values) value += 13.0;
            auto [su, sv] = momentum_rhs(u, v, p, re, scheme, cfg);
            for (std::size_t k = 0; k < gu.values.size(); ++k)
                expect_near(su.values[k], gu.values[k], "u pressure gauge invariance");
            for (std::size_t k = 0; k < gv.values.size(); ++k)
                expect_near(sv.values[k], gv.values[k], "v pressure gauge invariance");
            std::fill(p.values.begin(), p.values.end(), 0.0);
        }
        std::cout << "Production momentum stencil checks passed.\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
