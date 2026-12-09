#pragma once
#include <Constants.h>
#include <Enumerations.h>
#include <Spacetimes.h>
#include <Structs.h>
#include <Emission_Models.h>
#include <Step_Controller.h>
#include <gsl\gsl_multiroots.h>

class Geodesic_Integrator_class {

private:

    bool Force_scatter;

    double Max_affine_param;
    size_t Max_integration_count;

    /* ---------------------- Debug flags ---------------------- */

    int N_steps_rejected;
    int NaN_checker_count;

    /* ------------- Integration termination flags ------------- */

    bool Max_affine_param_reached;
    bool Max_integration_count_reached;
    bool Step_too_small;

    /* --------------------------------------------------------- */

    double Intermediate_RHS_log[RK_Integrator_tables::Table_size * e_Dynamic_state_size]{};
    double Current_Dynamic_state[e_Dynamic_state_size];

    double *Current_Optical_Depth;
    double *Current_Faraday_Q_Depth;
    double *Current_Faraday_V_Depth;

    Integrator_enums e_Active_integrator;

    std::shared_ptr<Ray_log_type> p_Ray_log_struct;
    std::shared_ptr<Spacetime_Base_Class> p_Spacetime;
    std::shared_ptr<Emission_models_class> p_Emission_Model;
    std::shared_ptr<Initial_conditions_type> p_Init_conditions;

    std::unique_ptr<Step_controller_class> p_Step_controller;

    /* --------------------------------- Internal functions --------------------------------- */

    Return_Values Run_NaN_checker(const double* const New_State, const double* const New_State_Embeded);

    void Run_Explicit_Runge_Kutta();

    void Check_integration_status();

    void Update_ray_log(const double* const New_State_vector);
    void Update_optical_depth();
    void Update_debug_log();

    const double get_dense_output(const double Param, const State_enums idx) const;

    bool get_constant_surface_crossing(const double Event_target, const int Event_idx, 
                                       double* const Global_State_at_Event, double* const Local_State_at_Event);

    bool get_interpolated_surface_crossing(double* const Global_State_at_Event, double* const Local_State_at_Event);

public:

    Geodesic_Integrator_class(const Simulation_Context_type* const p_Sim_Context, Results_type &p_Ray_results);

    /* ------ This gets filled only in simulation mode 3 ----- */
    Adaptive_RK_Integrator_debug_type* RK_Integrator_debug_log;

    bool continue_integration;
    Integration_status_enums e_Integration_status;
    bool propagate_optical_depth;

    bool Locate_event(Event_detection_enums e_Event, double* const State_at_Event_Global, double* const State_at_Event_Local);

    const double* const get_current_State_Vector_global() const;
    const double* const get_current_State_Vector_local() const;

    const double* const get_previous_State_Vector_global() const;
    const double* const get_previous_State_Vector_local() const;

    void Propagate_ray();

};