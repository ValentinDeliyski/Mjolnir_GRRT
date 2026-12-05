#pragma once
#define _USE_MATH_DEFINES
#include <iostream>
#include <format>
#include "Structs.h"
#include "Constants.h"
#include "Spacetimes.h"
#include "General_math_functions.h"
#include "General_GR_functions.h"
#include <Step_Controller.h>
#include <gsl/gsl_spline.h>

struct Hotspot_model_type {

private:

    Hotspot_position_type Current_Position;

    double Current_Velocity[4];
    bool Velocity_validity_flag;

    std::shared_ptr<Spacetime_Base_Class> p_Spacetime;
    std::unique_ptr<double[]> Hotspot_position_log;
    std::unique_ptr<double[]> Coord_time_log;

    Hotspot_position_type get_hotspot_position(const double Coord_time);

    gsl_spline* p_Hotspot_position_spline_instance[3];
    gsl_interp_accel* p_Spline_accelerator;

    double get_hotspot_profile(const Hotspot_profile_f_args_type* const p_Profile_parameters,
                               Profile_enums e_Profile_type) const;

    /*! @brief Computes the hotspot density and temperature at the current photon position and stores it in the
     *         p_Emission_medium_state struct.
     *
     *   \param [in] State_Vector - Pointer to the current photon state vector.
     *   \param [out] p_Emission_medium_state - Pointer to the struct that holds the current state of the hotspot.
     *   \return Nothing.
     */
    void get_density_and_temperature(const double* const State_Vector,
                                     Emission_medium_state_type* const p_Emission_medium_state);

    void Propagate_hotspot_position();

public:

    /* @brief Holds all the model parameteres for hotspot. */
    Hotspot_model_parameters_type s_Hotspot_params;

    /*! @brief Copies over the initial data from the Simulation Context struct to internal variables for the sake of convenience
     *
     *   \param [in] p_Sim_Context - Pointer to the Simulation Context struct.
     *   \return Nothing.
     */
    Hotspot_model_type(Hotspot_model_parameters_type Hotspot_params,
                       std::shared_ptr<Spacetime_Base_Class> p_Spacetime);

  
    void get_magnetic_field(const double* const Local_State_Vector,
                            const Metric_type* const p_Metric,
                            Emission_medium_state_type* const Emission_medium_state) const;

    bool is_inside_hotspot(const double* const State_Vector, Emission_medium_state_type* const Hotspot_State);

    double* const get_hotspot_velocity(const double* const Local_State_Vector);

};

