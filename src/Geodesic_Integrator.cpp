#include "Integrators.h"

Step_controller_class::Step_controller_class(const Step_Controller_parameters_type Controller_parameters) {

    this->Parameters = Controller_parameters;

    this->step = this->Parameters.Init_stepzie;
    this->previous_step = this->Parameters.Init_stepzie;

    this->current_err  = 1.0;
    this->prev_err     = 1.0;
    this->sec_prev_err = 1.0;

}

double Step_controller_class::get_max_step(const double r) const {

    const double Step_ratio = this->Parameters.Min_upper_stepsize / this->Parameters.Max_upper_stepsize;

    /* This thing should ideally be as close to 2 * Step_ratio / (1 - Step_ratio) as possible, while still being smaller. 
       When it is exactly equal to 2 * Step_ratio / (1 - Step_ratio), arctanh_arg becomes equal to 1. */
    const double c_coeff = 0.999 * 2 * Step_ratio / (1 - Step_ratio);
    const double arctanh_arg = 1 + c_coeff - (2 + c_coeff) * Step_ratio;

    if (std::abs(arctanh_arg) >= 1) {

        return this->Parameters.Max_upper_stepsize;

    }

    const double a_coeff = this->Parameters.Max_step_b_coeff * atanh(arctanh_arg) + this->Parameters.Dist_at_min_upper_stepsize / this->Parameters.Dist_to_Observer;

    return this->Parameters.Max_upper_stepsize * (tanh((r / this->Parameters.Dist_to_Observer - a_coeff) / this->Parameters.Max_step_b_coeff) + 1. + c_coeff) / (2. + c_coeff);

}

void Step_controller_class::update_step(const double r, const bool Is_inside_emission_medium) {

    this->previous_step = this->step;

    if (!this->Parameters.Use_adaptive_step) { return; }

    double PID_gain_I{}, PID_gain_P{}, PID_gain_D{}, Gustafsson_k1{}, Gustafsson_k2{};

    PID_gain_P = this->Parameters.RK_PID_gain_P;
    PID_gain_I = this->Parameters.RK_PID_gain_I;
    PID_gain_D = this->Parameters.RK_PID_gain_D;

    Gustafsson_k1 = this->Parameters.RK_Gustafsson_k1;
    Gustafsson_k2 = this->Parameters.RK_Gustafsson_k2;

    double Rel_step_increase{};

    switch (this->Parameters.Controller_type) {

    case PID:

        Rel_step_increase = this->Parameters.Safety_1 * pow(this->current_err, -PID_gain_I) *
                                                        pow(this->prev_err, PID_gain_P) *
                                                        pow(this->sec_prev_err, -PID_gain_D);

        break;

    default:

        Rel_step_increase = this->Parameters.Safety_1 * pow(this->current_err, -Gustafsson_k1) *
                                                        pow(this->current_err / this->prev_err, Gustafsson_k2);

        break;

    }

    const double max_stepsize = this->get_max_step(r);

    Rel_step_increase = std::min(this->Parameters.Max_rel_step_increase, std::max(this->Parameters.Min_rel_step_increase, Rel_step_increase));

    this->step *= Rel_step_increase;

    if (this->step > max_stepsize) { this->step = max_stepsize; };

    if (Is_inside_emission_medium) { this->step = std::min(this->step, this->Parameters.Max_step_inisde_emission_medium); }

}

Geodesic_Integrator_class::Geodesic_Integrator_class(const Simulation_Context_type* const p_Sim_Context, Results_type &p_Ray_results) {

    this->e_Active_integrator = p_Sim_Context->p_Init_Conditions->Integrator_params.e_Active_geodesic_integrator;

    /* ---------------------------------------- Init the internal flags ---------------------------------------- */
    this->propagate_optical_depth = p_Sim_Context->p_Init_Conditions->Integrator_params.Propagate_optical_depth;

    this->continue_integration = true;
    /* This currently exists because of the JNW naked singularity. 
       TODO: figure out a more elegant solution */
    this->Force_scatter = true;

    /* --- Integration termination flags --- */
    this->Step_too_small = false;
    this->e_Integration_status = e_Integration_ongoing;
    this->Max_affine_param_reached = false;
    this->Max_integration_count_reached = false;

    /* --------- Set the internal pointers to relevant classes / structs that the integrator uses --------- */
    this->p_Init_conditions = p_Sim_Context->p_Init_Conditions;
    this->p_Emission_Model = p_Sim_Context->p_Emission_Model;
    this->p_Ray_log_struct = p_Ray_results.Ray_log_struct;
    this->p_Spacetime = p_Sim_Context->p_Spacetime;

    this->Current_Optical_Depth = &p_Ray_results.Optical_Depth;
    this->Current_Faraday_Q_Depth = &p_Ray_results.Faraday_Q_Depth;
    this->Current_Faraday_V_Depth = &p_Ray_results.Faraday_V_Depth;

    /* -------- This thing is a unique pointer so I dont have to delete it manually when the integrator goes out of scope -------- */
    this->p_Step_controller = std::make_unique<Step_controller_class>(this->p_Init_conditions->Integrator_params.Geodesic_Step_Controller_Params);

    this->Max_affine_param = this->p_Init_conditions->Integrator_params.Max_affine_param;
    this->Max_integration_count = this->p_Init_conditions->Integrator_params.Max_integration_count;

    /* ----------------------------------------- Construct the initial state vector in global coords ----------------------------------------- */ 
    this->p_Ray_log_struct->Ray_path_log_global[e_t] = p_Sim_Context->p_Init_Conditions->Observer_params.init_time;
    this->p_Ray_log_struct->Ray_path_log_global[e_r] = p_Sim_Context->p_Init_Conditions->Observer_params.distance;
    this->p_Ray_log_struct->Ray_path_log_global[e_theta] = p_Sim_Context->p_Init_Conditions->Observer_params.inclination;
    this->p_Ray_log_struct->Ray_path_log_global[e_phi] = p_Sim_Context->p_Init_Conditions->Observer_params.azimuth;
    this->p_Ray_log_struct->Ray_path_log_global[e_p_phi] = p_Sim_Context->p_Init_Conditions->Init_Momentum[e_phi];
    this->p_Ray_log_struct->Ray_path_log_global[e_p_theta] = p_Sim_Context->p_Init_Conditions->Init_Momentum[e_theta];
    this->p_Ray_log_struct->Ray_path_log_global[e_p_r] = p_Sim_Context->p_Init_Conditions->Init_Momentum[e_r];
    this->p_Ray_log_struct->Ray_path_log_global[e_p_t] = p_Sim_Context->p_Init_Conditions->Init_Momentum[e_t];
    this->p_Ray_log_struct->Ray_path_log_global[e_step] = p_Sim_Context->p_Init_Conditions->Integrator_params.Geodesic_Step_Controller_Params.Init_stepzie;
    this->p_Ray_log_struct->Ray_path_log_global[e_ray_affine_param] = 0;

    /* ----------------------------------------- Construct the initial state vector in local coords ----------------------------------------- */
    this->p_Spacetime->Convert_global_to_local_coords(this->p_Ray_log_struct->Ray_path_log_global.get(), 
                                                      this->p_Ray_log_struct->Ray_path_log_global.get(), 
                                                      this->p_Ray_log_struct->Ray_path_log_local.get(),
                                                      e_Full_State_Vector);

    /* -------------------------------------- Set the initial internal dynamic state to the global one -------------------------------------- */
    memcpy(this->Current_Dynamic_state, this->p_Ray_log_struct->Ray_path_log_global.get(), e_Dynamic_state_size * sizeof(double));

    /* -------------------------- Set the internal debug tracker pointers to point to the external results struct --------------------------- */
    this->RK_Integrator_debug_log = &p_Ray_results.RK_integrator_debug_log;

    /* --- Init the per-step debug counters --- */
    this->N_steps_rejected = 0;
    this->NaN_checker_count = 0;

}

void Geodesic_Integrator_class::Update_optical_depth() {

    if (this->propagate_optical_depth and this->p_Ray_log_struct->Log_offset > 0) {

        Transfer_functions_type Total_Transfer_Functions{};

        for (int emission_medium = Disk; emission_medium < e_Emission_medium_number; emission_medium++) {

            Transfer_functions_type Temp_Transfer_functions{};

            this->p_Emission_Model->get_radiative_transfer_functions(this->get_previous_State_Vector_local(),
                                                                     static_cast<Emission_medium_enums>(emission_medium),
                                                                     &Temp_Transfer_functions);

            add_vectors(Temp_Transfer_functions.Faraday_functions, Total_Transfer_Functions.Faraday_functions, e_Stokes_param_num, Total_Transfer_Functions.Faraday_functions);

        }

        *this->Current_Optical_Depth += Total_Transfer_Functions.Absorbtion_functions[I] * this->p_Step_controller->previous_step * this->p_Init_conditions->central_object_mass * Constants::conversions::mass_to_cm;
        *this->Current_Faraday_Q_Depth += Total_Transfer_Functions.Faraday_functions[Q] * this->p_Step_controller->previous_step * this->p_Init_conditions->central_object_mass * Constants::conversions::mass_to_cm;
        *this->Current_Faraday_V_Depth += Total_Transfer_Functions.Faraday_functions[V] * this->p_Step_controller->previous_step * this->p_Init_conditions->central_object_mass * Constants::conversions::mass_to_cm;

    }

}

Return_Values Geodesic_Integrator_class::Run_NaN_checker(const double* const New_State, const double* const New_State_Embeded) {

    for (int idx = 0; idx < e_Full_state_size; idx++) {

        if (isnan(New_State[idx]) or isnan(New_State_Embeded[idx]) or isinf(New_State[idx]) or isinf(New_State_Embeded[idx])) {

            this->continue_integration = false;
            this->p_Step_controller->step /= 10.0;
            this->NaN_checker_count++;

            return ERROR;

        }

    }

    return OK;

}

void Geodesic_Integrator_class::Run_Explicit_Runge_Kutta() {

    if (RK78_Fehlberg != this->e_Active_integrator and RK78_DP != this->e_Active_integrator and RK54 != this->e_Active_integrator) {

        throw std::runtime_error("Wrong active integrator in Geodesic_Geodesic_Integrator_class::Run_Explicit_Runge_Kutta()!");

    }

    memset(this->Intermediate_RHS_log, 0, sizeof(double) * RK_Integrator_tables::Table_size * e_Dynamic_state_size);

    int RK_size = RK_Integrator_tables::RK78_DP::Stage_num;
    auto Stage_coeff = RK_Integrator_tables::RK78_DP::Coeff_deriv;
    auto Main_solution_coeff = RK_Integrator_tables::RK78_DP::Coeff_sol_main;
    auto Embedded_solution_coeff = RK_Integrator_tables::RK78_DP::Coeff_sol_embeded;

    if (RK78_Fehlberg == this->e_Active_integrator) {

        Stage_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_deriv;
        Main_solution_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_sol_main;
        Embedded_solution_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_sol_embeded;

    }
    else if (RK54 == this->e_Active_integrator) {

        Stage_coeff = RK_Integrator_tables::RK54::Coeff_deriv;
        Main_solution_coeff = RK_Integrator_tables::RK54::Coeff_sol_main;
        Embedded_solution_coeff = RK_Integrator_tables::RK54::Coeff_test_embeded;

        RK_size = RK_Integrator_tables::RK54::Stage_num;

    }

    double state_error[e_Dynamic_state_size]{};
    double temp_State_vector[e_Dynamic_state_size]{};

    double New_State_vector_main[e_Dynamic_state_size]{};
    double New_State_vector_embeded[e_Dynamic_state_size]{};

    for (int iteration = 0; iteration < RK_size; iteration++) {

        memcpy(temp_State_vector, this->Current_Dynamic_state, e_Dynamic_state_size * sizeof(double));

        for (int state_idx = 0; state_idx < e_Dynamic_state_size; state_idx++) {

            for (int derivative_idx = 0; derivative_idx < iteration; derivative_idx++) {

                temp_State_vector[state_idx] += -this->p_Step_controller->step * Stage_coeff[iteration][derivative_idx] * this->Intermediate_RHS_log[state_idx + derivative_idx * e_Dynamic_state_size];

            }
        }

        this->p_Spacetime->get_EOM(temp_State_vector, &this->Intermediate_RHS_log[iteration * e_Dynamic_state_size]);

    }

    for (int state_idx = 0; state_idx < e_Dynamic_state_size; state_idx++) {

        New_State_vector_main[state_idx] = this->Current_Dynamic_state[state_idx];
        New_State_vector_embeded[state_idx] = this->Current_Dynamic_state[state_idx];

        for (int derivative_idx = 0; derivative_idx < RK_size; derivative_idx++) {

            New_State_vector_main[state_idx] += -this->p_Step_controller->step * Main_solution_coeff[derivative_idx] * this->Intermediate_RHS_log[state_idx + derivative_idx * e_Dynamic_state_size];
            New_State_vector_embeded[state_idx] += -this->p_Step_controller->step * Embedded_solution_coeff[derivative_idx] * this->Intermediate_RHS_log[state_idx + derivative_idx * e_Dynamic_state_size];

        }

        state_error[state_idx] = New_State_vector_main[state_idx] - New_State_vector_embeded[state_idx];

    }

    if (ERROR == this->Run_NaN_checker(New_State_vector_main, New_State_vector_embeded)) { return; }

    this->p_Step_controller->update_state_errors(New_State_vector_main, state_error, this->e_Active_integrator, e_Dynamic_state_size);

    Emission_medium_state_type Disk_State{};
    bool Is_inside_emission_medium = false;

    if (this->p_Step_controller->current_err < 1.0 or !this->p_Step_controller->Parameters.Use_adaptive_step){

        if (this->propagate_optical_depth) {

            double Local_State_Vector[e_Full_state_size]{};

            this->p_Spacetime->Convert_global_to_local_coords(New_State_vector_main, New_State_vector_main, Local_State_Vector, e_Full_State_Vector);

            Is_inside_emission_medium = this->p_Emission_Model->p_Disk_Model->is_inside_disk(Local_State_Vector, &Disk_State) or
                                        this->p_Emission_Model->p_Hotspot_Model->is_inside_hotspot(Local_State_Vector, &Disk_State);

        }

        if (Is_inside_emission_medium and this->p_Step_controller->step > this->p_Step_controller->Parameters.Max_step_inisde_emission_medium) {

            this->continue_integration = false;

        }
        else {

            this->continue_integration = true;

        }

    }
    else {

        this->continue_integration = false;
        this->N_steps_rejected++;

    }    

    this->p_Step_controller->update_step(New_State_vector_main[e_r], Is_inside_emission_medium);

    if (this->p_Init_conditions->Metric_parameters.e_Spacetime == Janis_Newman_Winicour and this->p_Init_conditions->Metric_parameters.JNW_Gamma_Parameter < 0.5) {

        if (New_State_vector_main[e_r] - 2 * this->p_Init_conditions->Metric_parameters.Mass / this->p_Init_conditions->Metric_parameters.JNW_Gamma_Parameter < 1e-2 and this->Force_scatter) {

            New_State_vector_main[e_p_r] = -1 * abs(New_State_vector_main[e_p_r]);

            if (this->continue_integration) { this->Force_scatter = false; }

        }
    }

    if (this->continue_integration) {

        memcpy(this->Current_Dynamic_state, New_State_vector_main, e_Dynamic_state_size * sizeof(double));

        this->Update_ray_log(New_State_vector_main);
        this->Update_optical_depth();
        this->Update_debug_log();
        
        this->N_steps_rejected = 0;
        this->NaN_checker_count = 0;

    }

}

void Geodesic_Integrator_class::Update_ray_log(const double* const New_State_vector) {

    this->p_Ray_log_struct->Log_offset += 1;
    size_t& log_offset = this->p_Ray_log_struct->Log_offset;

    memcpy(&this->p_Ray_log_struct->Ray_path_log_global[log_offset * e_Full_state_size], New_State_vector, e_Dynamic_state_size * sizeof(double));

    this->p_Ray_log_struct->Ray_path_log_global[e_step + log_offset * e_Full_state_size] = this->p_Step_controller->previous_step;
    this->p_Ray_log_struct->Ray_path_log_global[e_ray_affine_param + log_offset * e_Full_state_size] = this->p_Ray_log_struct->Ray_path_log_global[e_ray_affine_param + (log_offset - 1) * e_Full_state_size] - this->p_Step_controller->previous_step;
    
    this->p_Spacetime->Convert_global_to_local_coords(&this->p_Ray_log_struct->Ray_path_log_global[log_offset * e_Full_state_size],
                                                      &this->p_Ray_log_struct->Ray_path_log_global[log_offset * e_Full_state_size],
                                                      &this->p_Ray_log_struct->Ray_path_log_local.get()[log_offset * e_Full_state_size],
                                                      e_Full_State_Vector);

}

void Geodesic_Integrator_class::Update_debug_log() {

    this->RK_Integrator_debug_log->N_steps_rejected[this->p_Ray_log_struct->Log_offset] = this->N_steps_rejected;
    this->RK_Integrator_debug_log->State_error_history[this->p_Ray_log_struct->Log_offset] = this->p_Step_controller->current_err;

}

void Geodesic_Integrator_class::Propagate_ray() {

    this->Run_Explicit_Runge_Kutta();
    this->Check_integration_status();

}

bool Geodesic_Integrator_class::get_constant_surface_crossing(const double Event_target, const int Event_idx, double* const Global_State_at_Event, double* const Local_State_at_Event) {

    const double* const Current_State = this->get_current_State_Vector_global();
    const double* const Prev_State = this->get_previous_State_Vector_global();

    /* Not every method is a first-same-as-last method, so the current RHS needs to be evaluated, rather than read off from Intermediate_RHS_log.
       I overwride the last entries in Intermediate_RHS_log. */
    int RK_size = RK_Integrator_tables::RK78_Fehlberg::Stage_num;

    if (RK54 == e_Active_integrator) { RK_size = RK_Integrator_tables::RK54::Stage_num; }

    double Current_RHS[e_Dynamic_state_size]{};
    this->p_Spacetime->get_EOM(Current_State, this->Intermediate_RHS_log + (RK_size - 1) * e_Dynamic_state_size);
    memcpy(Current_RHS, this->Intermediate_RHS_log + (RK_size - 1) * e_Dynamic_state_size, e_Dynamic_state_size * sizeof(double));

    // The RHS log stars at an offset 0, which is why the raw pointer corresponds to the beginning of the "previous" RHS
    const double* const& Prev_RHS = this->Intermediate_RHS_log;

    // The stepsize is negative (as we are doing backtracing), but the previous_step variable is > 0.
    const double& step = -this->p_Step_controller->previous_step;

    /* ========== Construct the polynomial coefficients - ax^3 + bx^2 + cx + d = 0 (these come from the dense output polynomial) ========== */
    const double a_coeff = step * (Current_RHS[Event_idx] + Prev_RHS[Event_idx]) - 2 * (Current_State[Event_idx] - Prev_State[Event_idx]);
    const double b_coeff = 3 * (Current_State[Event_idx] - Prev_State[Event_idx]) - step * (2 * Prev_RHS[Event_idx] + Current_RHS[Event_idx]);
    const double c_coeff = step * Prev_RHS[Event_idx];
    const double d_coeff = Prev_State[Event_idx] - Event_target;

    std::complex<double> Cubic_roots[3]{};
    get_cubic_polynomial_roots(a_coeff, b_coeff, c_coeff, d_coeff, Cubic_roots);

    double Event_interp_param = -1;

    for (int idx = 0; idx < 3; idx++) {

        if (abs(Cubic_roots[idx].imag()) < 1e-10 and Cubic_roots[idx].real() >= 0 and Cubic_roots[idx].real() <= 1) {

            Event_interp_param = Cubic_roots[idx].real();
            break;

        }

    }

    /* This check will pass only if no real roots lie in the interval [0, 1], which should never happen, but sometimes does for some reason. */
    if (Event_interp_param < 0 or Event_interp_param > 1) { return false; }

    for (int idx = 0; idx < e_Dynamic_state_size; idx++) {

        Global_State_at_Event[idx] = this->get_dense_output(Event_interp_param, static_cast<State_enums>(idx));

    }

    Global_State_at_Event[e_step] = abs(Event_interp_param * step);
    Global_State_at_Event[e_ray_affine_param] = Prev_State[e_ray_affine_param] + Event_interp_param * step;

    this->p_Spacetime->Convert_global_to_local_coords(Global_State_at_Event, Global_State_at_Event, Local_State_at_Event, e_Full_State_Vector);

    return true;

}

bool Geodesic_Integrator_class::get_interpolated_surface_crossing(double* const Global_State_at_Event, double* const Local_State_at_Event) {

    double Current_function = 1e100;
    double Min_function = 1e100;
    double Min_param = 0.0;
    double Param = 0.0;

    while (std::fabs(Current_function) > 1e-8) {

        Current_function = this->get_dense_output(Param, e_r) - this->p_Spacetime->get_surface_point(this->get_dense_output(Param, e_theta));
        Param += 0.01;

        if (std::fabs(Current_function) < std::fabs(Min_function)) {

            Min_function = Current_function;
            Min_param = Param;

        }

        if (Param > 1.0) { break; }

    }

    for (int idx = 0; idx < e_Dynamic_state_size; idx++) {

        Global_State_at_Event[idx] = this->get_dense_output(Min_param, static_cast<State_enums>(idx));

    }

    this->p_Spacetime->Convert_global_to_local_coords(Global_State_at_Event, Global_State_at_Event, Local_State_at_Event, e_Full_State_Vector);

    return true;

}

bool Geodesic_Integrator_class::Locate_event(Event_detection_enums e_Event, double* const Global_State_at_Event, double* const Local_State_at_Event) {

    int Event_idx{};
    double Event_target{};

    const double* const Current_State = this->get_current_State_Vector_global();
    const double* const Prev_State = this->get_previous_State_Vector_global();

    switch (e_Event) {

    case Event_detection_enums::e_Equatorial_crossing:

        if ((Current_State[e_theta] - std::numbers::pi / 2) * (Prev_State[e_theta] - std::numbers::pi / 2) > 0) { return false; }

        Event_idx = e_theta;
        Event_target = std::numbers::pi / 2;

        return this->get_constant_surface_crossing(Event_target, Event_idx, Global_State_at_Event, Local_State_at_Event);

    case Event_detection_enums::e_Celestial_Sphere_crossing:

        if ((std::fabs(Current_State[e_r]) - this->p_Init_conditions->Metric_parameters.Scattering_radius) * 
            (std::fabs(Prev_State[e_r]) - this->p_Init_conditions->Metric_parameters.Scattering_radius) > 0) { return false; }

        Event_idx = e_r;
        Event_target = this->p_Init_conditions->Metric_parameters.Scattering_radius;

        return this->get_constant_surface_crossing(Event_target, Event_idx, Global_State_at_Event, Local_State_at_Event);

    case Event_detection_enums::e_Object_surface_crossing:

        if (Object_surface_type_enums::e_Constant_r_surface == this->p_Spacetime->e_Surface_type) {

            const double Offset_object_boundary = this->p_Spacetime->get_surface_point(std::numbers::pi / 2) + this->p_Init_conditions->Metric_parameters.Min_distance_to_singular_point;

            if ((Current_State[e_r] - Offset_object_boundary) *
                (Prev_State[e_r] - Offset_object_boundary) > 0) {

                return false;

            }

            Event_idx = e_r;
            Event_target = Offset_object_boundary;

            return this->get_constant_surface_crossing(Event_target, Event_idx, Global_State_at_Event, Local_State_at_Event);

        }
        else {

            return this->get_interpolated_surface_crossing(Global_State_at_Event, Local_State_at_Event);

        }

    default:

        throw std::runtime_error("Unsupported event type in Geodesic_Integrator_class::Locate_event()!");

    }

}

const double Geodesic_Integrator_class::get_dense_output(const double Param, const State_enums idx) const {

    /* The source for this implementation is https://mezbanhabibi.ir/wp-content/uploads/2020/01/ordinary-differential-equations-vol.1.-Nonstiff-problems.pdf, equation (6.7) */

    int RK_size = RK_Integrator_tables::RK78_Fehlberg::Stage_num;
    if (RK54 == e_Active_integrator) { RK_size = RK_Integrator_tables::RK54::Stage_num; }

    const double* const Current_State = this->get_current_State_Vector_global();
    const double* const Prev_State = this->get_previous_State_Vector_global();

    double Current_RHS[e_Dynamic_state_size]{};
    memcpy(Current_RHS, this->Intermediate_RHS_log + (RK_size - 1) * e_Dynamic_state_size, e_Dynamic_state_size * sizeof(double));

    const double* const &Prev_RHS = this->Intermediate_RHS_log;
    const double& step = -this->p_Step_controller->previous_step;

    return (1. - Param) * Prev_State[idx] + Param * Current_State[idx] + Param * (Param - 1.) * ((1. - 2. * Param) * (Current_State[idx] - Prev_State[idx]) + (Param - 1.) * step * Prev_RHS[idx] + Param * step * Current_RHS[idx]);

}

void Geodesic_Integrator_class::Check_integration_status() {

    /* This needs to use the internal dynamic state, because it is kept in "global coordainates" (which so far only affects the wormhole). */
    this->e_Integration_status = this->p_Spacetime->check_integration_status(this->Current_Dynamic_state);

    if (Integration_status_enums::e_Scattered == this->e_Integration_status or
        Integration_status_enums::e_Hit_object == this->e_Integration_status) { return; }

    this->Max_affine_param_reached = std::abs(this->get_current_State_Vector_global()[e_ray_affine_param]) >= this->Max_affine_param;

    if (this->Max_affine_param_reached) { 
        
        std::cout << "Max affine parameter value reached! \n"; 
        this->e_Integration_status = Integration_status_enums::e_Max_affine_param_reached;
        return;

    }

    this->Step_too_small = this->p_Step_controller->step < std::numeric_limits<double>::min();

    if (this->Step_too_small) { 
        
        std::cout << "Step too small! \n";
        this->e_Integration_status = Integration_status_enums::e_Stepsize_too_small;
        return;
    
    }

    this->Max_integration_count_reached = this->p_Ray_log_struct->Log_offset >= this->Max_integration_count - 1;

    if (this->Max_integration_count_reached) { 
        
        std::cout << "Max iterations reached! \n";
        this->e_Integration_status = Integration_status_enums::e_Max_iterations_reached;
        return;
    
    }

}

const double* const Geodesic_Integrator_class::get_current_State_Vector_global() const {

    return &this->p_Ray_log_struct->Ray_path_log_global[this->p_Ray_log_struct->Log_offset * e_Full_state_size];

}

const double* const Geodesic_Integrator_class::get_previous_State_Vector_global() const {

    if (this->p_Ray_log_struct->Log_offset > 0) {

        return &this->p_Ray_log_struct->Ray_path_log_global[(this->p_Ray_log_struct->Log_offset - 1) * e_Full_state_size];
    }
    else {

        return &this->p_Ray_log_struct->Ray_path_log_global[this->p_Ray_log_struct->Log_offset * e_Full_state_size];

    }
    
}

const double* const Geodesic_Integrator_class::get_current_State_Vector_local() const {

    return &this->p_Ray_log_struct->Ray_path_log_local.get()[this->p_Ray_log_struct->Log_offset * e_Full_state_size];

}

const double* const Geodesic_Integrator_class::get_previous_State_Vector_local() const {

    if (this->p_Ray_log_struct->Log_offset > 0) {

        return &this->p_Ray_log_struct->Ray_path_log_local.get()[(this->p_Ray_log_struct->Log_offset - 1) * e_Full_state_size];
    }
    else {

        return &this->p_Ray_log_struct->Ray_path_log_local.get()[this->p_Ray_log_struct->Log_offset * e_Full_state_size];

    }

}