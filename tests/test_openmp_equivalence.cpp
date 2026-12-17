// Verify equivalence of the shared production solver at one and four threads.
#define main lidcavity_cli_main
#include "../src/lid_cavity.cpp"
#undef main
#include <omp.h>

static void compare(const Field& a,const Field& b,const char* name) {
    if(a.rows!=b.rows||a.cols!=b.cols||!all_finite(a)||!all_finite(b))
        throw std::runtime_error(std::string("Invalid fields: ")+name);
    for(std::size_t k=0;k<a.values.size();++k) {
        const double scale=std::max({1.0,std::abs(a.values[k]),std::abs(b.values[k])});
        if(std::abs(a.values[k]-b.values[k])>1e-12*scale)
            throw std::runtime_error(std::string("OpenMP mismatch: ")+name);
    }
}
int main() {
    try {
        omp_set_dynamic(0);
        Config cfg;
        cfg.max_iterations=12;
        cfg.minimum_iterations=100;
        cfg.save_fields=false;
        for(const std::string pressure: {"RBSOR","MG"}) {
            omp_set_num_threads(1);
            const auto one=solve_case(1,64,100,"upwind",pressure,cfg);
            omp_set_num_threads(4);
            const auto four=solve_case(2,64,100,"upwind",pressure,cfg);
            if(one.status!="max_iterations"||four.status!=one.status
               ||one.iterations!=12||four.iterations!=12
               ||one.actual_threads!=1||four.actual_threads!=4
               ||one.failed_pressure_solves!=0||four.failed_pressure_solves!=0)
                throw std::runtime_error("OpenMP fixed-work regression did not complete");
            compare(one.u_face,four.u_face,"u");
            compare(one.v_face,four.v_face,"v");
            compare(one.pressure,four.pressure,"p");
            std::cout<<pressure<<" one/four thread field equivalence passed\n";
        }
        return 0;
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
