#include "data.hpp"
#include "physics.hpp"
#include "solver.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>

namespace uaccr {

void error_curve(UniAcc& class_ec, const std::string& path_ec, const std::string& format_ec, 
                 const std::vector<double>& var_list_ec) {
    /**
     * Drawing the residual error curve (stability analysis)
     */
    std::cout << "Computing error curve for stability analysis..." << std::endl;
    
    class_ec.para_mass();
    class_ec.para_spin();
    class_ec.para_radius();
    class_ec.para_element();
    
    // Create output file
    std::ofstream file(path_ec + "/stable_results.csv");
    file << "m_dot,f,zeta,T_i,T_e,stable\n";
    
    for (double m_dot_ec : var_list_ec) {
        class_ec.m_dot = m_dot_ec;
        class_ec.para_m_dot();
        
        // Get solutions
        auto [stable_t_ff, stable_q_ff, f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff,
              solution_get_ff, cooling_get_ff, stable_get_ff] = find_f(class_ec);
        
        // Write results
        for (size_t i = 0; i < f_get_ff.size(); ++i) {
            file << std::scientific << std::setprecision(6)
                 << m_dot_ec << "," << f_get_ff[i] << "," << zeta_get_ff[i] << ","
                 << T_i_get_ff[i] << "," << T_e_get_ff[i] << "," << stable_get_ff[i] << "\n";
        }
    }
    
    file.close();
    std::cout << "Error curve computation completed." << std::endl;
}

void branch(UniAcc& class_br, const std::string& path_br, const std::vector<double>& var_list_br) {
    /**
     * Compute the solution branches and other results
     */
    std::cout << "Computing solution branches..." << std::endl;
    
    class_br.para_mass();
    class_br.para_spin();
    class_br.para_radius();
    class_br.para_element();
    
    // Create output file
    std::ofstream file(path_br + "/branch_results.csv");
    file << "m_dot,f,zeta,T_i,T_e,v,omega,H,rho,stable\n";
    
    for (double m_dot_br : var_list_br) {
        class_br.m_dot = m_dot_br;
        class_br.para_m_dot();
        
        // Get solutions
        auto [stable_t_ff, stable_q_ff, f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff,
              solution_get_ff, cooling_get_ff, stable_get_ff] = find_f(class_br);
        
        // Write results
        for (size_t i = 0; i < f_get_ff.size(); ++i) {
            class_br.structure(f_get_ff[i], zeta_get_ff[i]);
            file << std::scientific << std::setprecision(6)
                 << m_dot_br << "," << f_get_ff[i] << "," << zeta_get_ff[i] << ","
                 << T_i_get_ff[i] << "," << T_e_get_ff[i] << ","
                 << class_br.v << "," << class_br.omega << "," << class_br.H << ","
                 << class_br.rho << "," << stable_get_ff[i] << "\n";
        }
    }
    
    file.close();
    std::cout << "Branch computation completed." << std::endl;
}

void distribution(UniAcc& class_dis, const std::string& path_dis, const std::vector<double>& var_list_dis) {
    /**
     * Compute the radial distribution
     */
    std::cout << "Computing radial distribution..." << std::endl;
    
    class_dis.para_mass();
    class_dis.para_spin();
    class_dis.para_element();
    
    // Create output file
    std::ofstream file(path_dis + "/distribution_results.csv");
    file << "r,f,zeta,T_i,T_e,v,omega,H,rho,stable\n";
    
    for (double r_dis : var_list_dis) {
        class_dis.r = r_dis;
        class_dis.para_radius();
        
        // Get solutions
        auto [stable_t_ff, stable_q_ff, f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff,
              solution_get_ff, cooling_get_ff, stable_get_ff] = find_f(class_dis);
        
        // Write results
        for (size_t i = 0; i < f_get_ff.size(); ++i) {
            class_dis.structure(f_get_ff[i], zeta_get_ff[i]);
            file << std::scientific << std::setprecision(6)
                 << r_dis << "," << f_get_ff[i] << "," << zeta_get_ff[i] << ","
                 << T_i_get_ff[i] << "," << T_e_get_ff[i] << ","
                 << class_dis.v << "," << class_dis.omega << "," << class_dis.H << ","
                 << class_dis.rho << "," << stable_get_ff[i] << "\n";
        }
    }
    
    file.close();
    std::cout << "Distribution computation completed." << std::endl;
}

void condensation(UniAcc& class_cond, const std::string& path_cond, const std::vector<double>& var_list_cond) {
    /**
     * Compute the condensation model
     */
    std::cout << "Computing condensation model..." << std::endl;
    
    class_cond.para_mass();
    class_cond.para_spin();
    class_cond.para_element();
    
    // Create output file
    std::ofstream file(path_cond + "/condensation_results.csv");
    file << "r,m_dot_c,m_dot_d,f,T_i,T_e,T_cpl,T_eff_d,stable\n";
    
    // Use find_luminosity for condensation model
    auto [m_dot_fl, m_dot_d_fl, f_fl, T_i_fl, T_e_fl, T_cpl_fl, T_eff_d_fl,
          solution_fl, cooling_fl, stable_fl] = find_luminosity(class_cond, class_cond.m_dot, var_list_cond);
    
    // Write results
    for (size_t i = 0; i < var_list_cond.size(); ++i) {
        file << std::scientific << std::setprecision(6)
             << var_list_cond[i] << "," << m_dot_fl[i] << "," << m_dot_d_fl[i] << ","
             << f_fl[i] << "," << T_i_fl[i] << "," << T_e_fl[i] << ","
             << T_cpl_fl[i] << "," << T_eff_d_fl[i] << "," << stable_fl[i] << "\n";
    }
    
    file.close();
    std::cout << "Condensation computation completed." << std::endl;
}

}  // namespace uaccr
