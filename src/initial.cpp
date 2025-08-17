#include "initial.hpp"
#include "physics.hpp"
#include "data.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <filesystem>

namespace uaccr {

void mp_run() {
    /**
     * The setting for parallel processing
     */
    // Placeholder for parallel processing setup
    std::cout << "Parallel processing setup (placeholder)" << std::endl;
}

void accretion(const std::string& folder_path) {
    /**
     * The main function for computation
     * 
     * Args:
     *     folder_path: The path for saving results
     */
    std::cout << "Starting accretion computation..." << std::endl;
    std::cout << "Folder path: " << folder_path << std::endl;
    
    // Create UniAcc instance
    UniAcc accretion_flow;
    
    // Get parameters from file
    auto [task_name, fig_type, var_list, safe] = get_params(accretion_flow, folder_path);
    
    std::cout << "Task: " << task_name << std::endl;
    std::cout << "Figure type: " << fig_type << std::endl;
    std::cout << "Variables: " << var_list.size() << " items" << std::endl;
    
    // Execute based on task type
    if (task_name == "branch") {
        branch(accretion_flow, folder_path, var_list);
    } else if (task_name == "distribution") {
        distribution(accretion_flow, folder_path, var_list);
    } else if (task_name == "condensation") {
        condensation(accretion_flow, folder_path, var_list);
    } else if (task_name == "error_curve") {
        error_curve(accretion_flow, folder_path, fig_type, var_list);
    } else {
        std::cout << "Unknown task: " << task_name << std::endl;
    }
    
    std::cout << "Computation completed." << std::endl;
}

void get_dir(const std::string& path_given) {
    /**
     * Create a folder under given path
     * 
     * Args:
     *     path_given: The path for creating folder
     */
    try {
        std::filesystem::create_directories(path_given);
        std::cout << "Created directory: " << path_given << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Error creating directory " << path_given << ": " << e.what() << std::endl;
    }
}

std::vector<std::vector<std::string>> get_path(const std::string& file_path) {
    /**
     * Get the path for saving results
     * 
     * Args:
     *     file_path: The folder saving the input file
     * 
     * Return:
     *     A vector recording the paths for saving results
     */
    std::vector<std::vector<std::string>> paths;
    
    // Create basic result paths
    std::vector<std::string> result_paths = {
        file_path + "/results",
        file_path + "/figures",
        file_path + "/data"
    };
    
    paths.push_back(result_paths);
    
    // Create directories
    for (const auto& path : result_paths) {
        get_dir(path);
    }
    
    return paths;
}

std::tuple<std::string, std::string, std::vector<double>, int> 
get_params(UniAcc& className, const std::string& folder_path) {
    /**
     * Get parameters from file
     * 
     * Args:
     *     className: The UniAcc instance
     *     folder_path: The folder path
     * 
     * Return:
     *     Tuple of (task_name, fig_type, var_list, safe)
     */
    std::string task_name = "branch";  // Default task
    std::string fig_type = "png";      // Default figure type
    std::vector<double> var_list;      // Variable list
    int safe = 1;                      // Safety flag
    
    // Try to read parameters from file
    std::string param_file = folder_path + "/params.txt";
    std::ifstream file(param_file);
    
    if (file.is_open()) {
        std::string line;
        while (std::getline(file, line)) {
            std::istringstream iss(line);
            std::string key, value;
            if (std::getline(iss, key, '=') && std::getline(iss, value)) {
                if (key == "task") {
                    task_name = value;
                } else if (key == "fig_type") {
                    fig_type = value;
                } else if (key == "m") {
                    className.m = std::stod(value);
                } else if (key == "a") {
                    className.a = std::stod(value);
                } else if (key == "r") {
                    className.r = std::stod(value);
                } else if (key == "m_dot") {
                    className.m_dot = std::stod(value);
                } else if (key == "alpha") {
                    className.alpha = std::stod(value);
                } else if (key == "beta") {
                    className.beta = std::stod(value);
                } else if (key == "var_list") {
                    // Parse comma-separated values
                    std::istringstream var_stream(value);
                    std::string var_str;
                    while (std::getline(var_stream, var_str, ',')) {
                        var_list.push_back(std::stod(var_str));
                    }
                }
            }
        }
        file.close();
    } else {
        // Default parameters if file doesn't exist
        std::cout << "Parameter file not found, using defaults" << std::endl;
        
        // Set default element abundance
        className.C[1] = 0.75;  // Hydrogen
        className.C[2] = 0.25;  // Helium
        
        // Default variable list (m_dot values)
        for (double m_dot = 0.001; m_dot <= 1.0; m_dot *= 1.5) {
            var_list.push_back(m_dot);
        }
    }
    
    // Initialize derived parameters
    className.para_mass();
    className.para_spin();
    className.para_radius();
    className.para_element();
    
    return std::make_tuple(task_name, fig_type, var_list, safe);
}

}  // namespace uaccr
