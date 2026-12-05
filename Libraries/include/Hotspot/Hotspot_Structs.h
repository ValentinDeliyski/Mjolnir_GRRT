#pragma once
#include "Enumerations.h"
#include "Common_Model_Structs.h"
#include <Integrator_Structs.h>

/*!
 *
 * @brief This stuct exists as a convenient way to pass the profile parameters to the get_hotspot_profile()
 * function. It looks like it doubles the role of the Hotspot_profile_type struct and this is intentional.
 * That struct contains the equivalent of the parameters listed below for both the temperature and density.
 * The get_hotspot_profile() function should not be concerned which quantity's profile is requested. 
 * This struct acts as an abstraction layer for purpose.
 * 
 */
struct Hotspot_profile_f_args_type {

    /* ======== Gaussian parameters ======== */

    double Gaussian_variable{};
    double Gaussian_spread{};
    double Gaussian_mean{};

    /* ======== Spherical parameters ======== */

    double Distance_from_sphere_center{};
    double Sphere_radius{};

    /* ======== Power law parameters ======== */

    double Power_law_variable{};
    double Power_law_power{};
    double Power_law_scale{};

};

struct Hotspot_profile_type {

	double Density_power_law_scale;

	double Density_power_law_power;

	double Temperature_power_law_scale;

	double Temperature_power_law_power;

	/*! @brief Standard deviation of the Gaussian density profile. */
	double Density_gaussian_spread;

	/*! @brief Standard deviation of the Gaussian temperature profile. */
	double Temperature_gaussian_spread;


	/*! @brief Standard deviation of the Gaussian temporal profile. */
	double Temporal_gaussian_spread;

	/*! @brief Radius of the hotspot. Only affects the Spherical profile. */
	double Radius;

    /*! @brief The magnetic field profile parameter struct. */
    Phenomenological_mag_field_params_type Mag_field_params;

	/* =============================================================================================== */

	/*! @brief Coordinate time offset relative to the ijection time of maximum hotspot density. */
	double Rel_t_at_max_density;

	/*! Coordinate time at which the hotspot begins to "exist". */
	double Injection_time;

	/*!  @brief Coordinate time offset relative to the injection time at which the hotspot stops "existing". */
	double Lifetime;

};

struct Hotspot_model_parameters_type {

    bool Enable_flag{};

    /*! @brief Specifies the statistical ensamble of the hotspot. */
    Ensamble_enums Ensamble_type{};

    /*! @brief Specifies the density profile of the hotspot. The current supported profiles are:
       - Gaussian
       - Sphere with a constant Radius  */
    Profile_enums Density_profile_type{};

    /*! @brief Specifies the temperature profile of the hotspot. The current supported profiles are:
       - Gaussian
       - Sphere with a constant Radius */
    Profile_enums Temperature_profile_type{};

    /*! @brief Specifies the velocity profile of the hotspot. */
    Velocity_enums Velocity_profile_type{};

    /*! @brief The hotspot initial position, specified as [Time, Distance, Polar Angle, Azimuth Angle]. */
    double Init_Position[4]{};

    /*! @brief Struct that holds the hotspot profile parameters. */
    Hotspot_profile_type Profile_params{};

    /*! @brief The peak density value in [1 / cm^3]. */
    double Electron_density_scale{};

    /*! @brief The peak temperature value in [K]. */
    double Electron_temperature_scale{};

    /*! @brief The density at which we start evaluating the emission. */
    double Threshold_relative_density{};

    Integrator_enums e_Position_integrator{};

    Step_Controller_parameters_type s_Position_step_controller_params{};

    size_t Max_step_count{};

};
