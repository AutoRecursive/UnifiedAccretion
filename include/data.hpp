#ifndef DATA_HPP
#define DATA_HPP

#include <vector>
#include <string>

namespace uaccr {

// Forward declaration
class UniAcc;

/**
 * Drawing the residual error curve (stability analysis)
 * 
 * Args:
 *     class_ec: The name of the instance for the class UniAcc
 *     path_ec: The path for saving results
 *     format_ec: Picture format
 *     var_list_ec: The list recording the variables
 */
void error_curve(UniAcc& class_ec, const std::string& path_ec, const std::string& format_ec, 
                 const std::vector<double>& var_list_ec);

/**
 * Compute the solution branches and other results
 * 
 * Args:
 *     class_br: The name of the instance for the class UniAcc
 *     path_br: The path for saving results
 *     var_list_br: The list recording the variables
 */
void branch(UniAcc& class_br, const std::string& path_br, const std::vector<double>& var_list_br);

/**
 * Compute the radial distribution
 * 
 * Args:
 *     class_dis: The name of the instance for the class UniAcc
 *     path_dis: The path for saving results
 *     var_list_dis: The list recording the variables
 */
void distribution(UniAcc& class_dis, const std::string& path_dis, const std::vector<double>& var_list_dis);

/**
 * Compute the condensation model
 * 
 * Args:
 *     class_cond: The name of the instance for the class UniAcc
 *     path_cond: The path for saving results
 *     var_list_cond: The list recording the variables
 */
void condensation(UniAcc& class_cond, const std::string& path_cond, const std::vector<double>& var_list_cond);

}  // namespace uaccr

#endif  // DATA_HPP
