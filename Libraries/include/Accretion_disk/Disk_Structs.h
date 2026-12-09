#pragma once
#include "Common_Model_Structs.h"
#include "Enumerations.h"
#include <string>
#include <memory>

/*!
 *
 * @brief This stuct exists as a convenient way to pass the profile parameters to the get_disk_profile()
 * function. It looks like it doubles the role of the Common_RIAF_params_type struct and this is intentional. 
 * That struct contains the equivalent of the parameters listed below for both the temperature, density and 
 * magnetic field. The get_disk_profile() function should not be concerned which quantity's profile is requested. 
 * This struct acts as an abstraction layer for purpose.
 *
 */
struct Disk_profile_f_args_type {

    /*! @brief The power law variable ~ (power_law_scale / radial_coordinate)^power */
    double radial_coordinate{};

    /*! @brief The power law scale ~ (power_law_scale / radial_coordinate)^power */
    double power_law_scale{};

    /*! @brief The power law exponent ~ (power_law_scale / radial_coordinate)^power */
    double power{};

    /*! @brief The variable of the vertical gaussian ~ exp(-(gauss_var - gauss_mean)^2 / gauss_std^2 / 2) */
    double gaussian_variable{};

    /*! @brief The mean of the vertical gaussian ~ exp(-(gauss_var - gauss_mean)^2 / gauss_std^2 / 2) */
    double gaussian_mean{};

    /*! @brief The standard deviation of the vertical gaussian ~ exp(-(gauss_var - gauss_mean)^2 / gauss_std^2 / 2) */
    double gaussian_std{};

    /*! @brief The cutoff radius for the radial gaussian ~ exp(-(r - cutoff_radius)^2 / cutoff_scale^2 / 2) */
    double cutoff_radius{};

    /*! @brief The cutoff scale for the radial gaussian ~ exp(-(r - cutoff_radius)^2 / cutoff_scale^2 / 2) */
    double cutoff_scale{};

};

struct Numerical_disk_params_type {

    double Density_Polytrope_coeff;
    double Density_Polytrope_index;

    double Mag_pressure_Polytrope_coeff;
    double Mag_pressure_Polytrope_index;

    size_t theta_grid_size;
    size_t r_grid_size;

    double theta_min;
    double theta_max;

    double r_min;
    double r_max;

    std::shared_ptr<double[]> Theta_coord_grid;
    std::shared_ptr<double[]> R_coord_grid;

    std::shared_ptr<double[]> Density_data;

    /* @brief String with the full path to the disk density XML. */
    std::string Density_file_path;

    Spline_selection_enums e_Spline_type;

};

struct Common_RIAF_params_type {

    double Disk_opening_angle;

    double Density_power_law_scale;

    double Density_power_law_power;

    double Temperature_power_law_scale;

    double Temperature_power_law_power;

    double Density_cutoff_radius;

    double Density_cutoff_scale;

    double Temperature_cutoff_radius;

    double Temperature_cutoff_scale;

    /*! @brief The peak density value in [1 / cm^3]. */
    double Electron_density_scale{};

    /*! @brief The peak temperature value in [K]. */
    double Electron_temperature_scale{};

    Phenomenological_mag_field_params_type Mag_field_params{};

};

struct Colab_test_1_params_type {

    double Density_scale;

    double Radial_scale;

    double Vertical_scale;

    Phenomenological_mag_field_params_type Mag_field_params{};

};


struct Novikov_Thorne_params_type {

    double r_in;

    double r_out;

    double Mag_field_geometry[3];

};


struct Disk_model_parameters_type {

    bool Enable_flag{};

    double r_ISCO;

    double Ang_momentum_below_ISCO;

    double Ang_momentum_exponent;

    /*! @brief Specifies the used model of the disk. */
    Disk_model_enums e_Disk_model{};

    /*! @brief Specifies the statistical ensamble of the disk. */
    Ensamble_enums Ensamble_type{};

    /*! @brief Specifies the velocity profile of the disk. */
    Velocity_enums Velocity_profile_type{};

    /*! @brief Specifies the relative density at which we start evaluating the emission of the disk. */
    double Threshold_relative_density{};

    double Disk_central_density{};

    /* ========= The disk profile parameters ========= */

    Common_RIAF_params_type Common_RIAF_params{};

    Colab_test_1_params_type Colab_test_1_params{};

    Novikov_Thorne_params_type Novikov_Thorne_params{};

    Numerical_disk_params_type Numerical_disk_params{};

};
