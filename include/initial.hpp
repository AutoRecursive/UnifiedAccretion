#ifndef INITIAL_HPP
#define INITIAL_HPP

#include <string>
#include <vector>

namespace uaccr {

// Forward declaration
class UniAcc;

/**
 * The setting for parallel processing
 */
void mp_run();

/**
 * The main function for computation
 * 
 * Args:
 *     folder_path: The path for saving results
 */
void accretion(const std::string& folder_path);

/**
 * Create a folder under given path
 * 
 * Args:
 *     path_given: The path for creating folder
 */
void get_dir(const std::string& path_given);

/**
 * Get the path for saving results
 * 
 * Args:
 *     file_path: The folder saving the input file
 * 
 * Return:
 *     A vector recording the paths for saving results
 */
std::vector<std::vector<std::string>> get_path(const std::string& file_path);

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
std::tuple<std::string, std::string, std::vector<double>, int> 
get_params(UniAcc& className, const std::string& folder_path);

}  // namespace uaccr

#endif  // INITIAL_HPP
