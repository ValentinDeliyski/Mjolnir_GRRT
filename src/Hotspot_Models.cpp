#include "Hotspot/Hotspot_Models.h"

Hotspot_model_type::Hotspot_model_type(Hotspot_model_parameters_type Hotspot_params,
                                       std::shared_ptr<Spacetime_Base_Class> p_Spacetime) {

    if (nullptr != p_Spacetime) {

        this->p_Spacetime = p_Spacetime;
        this->s_Hotspot_params = Hotspot_params;

    }
    else { throw std::runtime_error("Could not load the hotspot parameter struct! \n"); }

    memset(this->Current_Velocity, 0, 4 * sizeof(double));

    this->Current_Position.Distance = this->s_Hotspot_params.Init_Position[e_r];
    this->Current_Position.Inclination = this->s_Hotspot_params.Init_Position[e_theta];
    this->Current_Position.Azimuth = this->s_Hotspot_params.Init_Position[e_phi];

    this->Velocity_validity_flag = true;

    this->Propagate_hotspot_position();

}

void Hotspot_model_type::Propagate_hotspot_position() {

    this->Hotspot_position_log = std::make_unique<double[]>(this->s_Hotspot_params.Max_step_count * 3);
    this->Coord_time_log = std::make_unique<double[]>(this->s_Hotspot_params.Max_step_count);

    if (RK78_Fehlberg != this->s_Hotspot_params.e_Position_integrator and 
        RK78_DP != this->s_Hotspot_params.e_Position_integrator and 
        RK54 != this->s_Hotspot_params.e_Position_integrator) {

        throw std::runtime_error("Wrong active integrator in Hotspot_model_type::Propagate_hotspot_position(!");

    }

    auto Step_controller = Step_controller_class(this->s_Hotspot_params.s_Position_step_controller_params);

    double ThreeVelocity_log[3 * RK_Integrator_tables::Table_size]{};

    int RK_size = RK_Integrator_tables::RK78_DP::Stage_num;
    auto Stage_coeff = RK_Integrator_tables::RK78_DP::Coeff_deriv;
    auto Main_solution_coeff = RK_Integrator_tables::RK78_DP::Coeff_sol_main;
    auto Embedded_solution_coeff = RK_Integrator_tables::RK78_DP::Coeff_sol_embeded;
    auto Coord_time_coeffs = RK_Integrator_tables::RK78_DP::Coeff_var;

    if (RK78_Fehlberg == this->s_Hotspot_params.e_Position_integrator) {

        Stage_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_deriv;
        Main_solution_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_sol_main;
        Embedded_solution_coeff = RK_Integrator_tables::RK78_Fehlberg::Coeff_sol_embeded;
        Coord_time_coeffs = RK_Integrator_tables::RK78_Fehlberg::Coeff_var;

    }
    else if (RK54 == this->s_Hotspot_params.e_Position_integrator) {

        Stage_coeff = RK_Integrator_tables::RK54::Coeff_deriv;
        Main_solution_coeff = RK_Integrator_tables::RK54::Coeff_sol_main;
        Embedded_solution_coeff = RK_Integrator_tables::RK54::Coeff_test_embeded;

        RK_size = RK_Integrator_tables::RK54::Stage_num;

    }

    double Coord_time = this->s_Hotspot_params.Profile_params.Injection_time;
    double Position[3] = { this->Current_Position.Distance,
                           this->Current_Position.Inclination,
                           this->Current_Position.Azimuth };

    memcpy(this->Hotspot_position_log.get(), Position, 3 * sizeof(double));
    this->Coord_time_log[0] = Coord_time;

    double state_error[3]{};
    double temp_State_vector[3]{};
    double New_State_vector_main[3]{};
    double New_State_vector_embeded[3]{};

    double* Current_fourVelocity = nullptr;

    bool Continue_integration = false;
    size_t Integration_count = 0;

    while (Coord_time < this->s_Hotspot_params.Profile_params.Injection_time + this->s_Hotspot_params.Profile_params.Lifetime and
           Integration_count < this->s_Hotspot_params.Max_step_count and 
           Position[e_r - 1] - this->p_Spacetime->get_surface_point(Position[e_theta - 1]) > 1e-1 and
           this->Velocity_validity_flag) {

        for (size_t iteration = 0; iteration < RK_size; iteration++) {

            memcpy(temp_State_vector, Position, 3 * sizeof(double));

            for (size_t state_idx = 0; state_idx < 3; state_idx++) {

                for (size_t derivative_idx = 0; derivative_idx < iteration; derivative_idx++) {

                    temp_State_vector[state_idx] -= Step_controller.step * Stage_coeff[iteration][derivative_idx] * ThreeVelocity_log[state_idx + derivative_idx * 3];

                }
            }

            double temp_State_vector_w_time[4] = { Coord_time + Coord_time_coeffs[iteration] * Step_controller.step ,
                                                   temp_State_vector[e_r - 1],
                                                   temp_State_vector[e_theta - 1],
                                                   temp_State_vector[e_phi - 1] };

            Current_fourVelocity = this->get_hotspot_velocity(temp_State_vector_w_time);

            if (not this->Velocity_validity_flag) { 
                
                std::cout << std::format("WRNING: Invalid hotspot velocity at r = {}, theta = {}, phi = {}", 
                                          temp_State_vector[e_r - 1], 
                                          temp_State_vector[e_theta - 1], 
                                          temp_State_vector[e_phi - 1]);
                
                continue; 
            
            }

            /* The -1 offset is because I only want to store the threevelocity dr/dt, dtheta/dt and dphi/dt in this log. My enums are setup for
               e_r being the second elements in the state arrays, so I have to offset it back by one. */
            ThreeVelocity_log[iteration * 3 + e_r - 1] = Current_fourVelocity[e_r] / Current_fourVelocity[e_t];
            ThreeVelocity_log[iteration * 3 + e_theta - 1] = Current_fourVelocity[e_theta] / Current_fourVelocity[e_t];
            ThreeVelocity_log[iteration * 3 + e_phi - 1] = Current_fourVelocity[e_phi] / Current_fourVelocity[e_t];

        }

        for (size_t state_idx = 0; state_idx < 3; state_idx++) {

            New_State_vector_main[state_idx] = Position[state_idx];
            New_State_vector_embeded[state_idx] = Position[state_idx];

            for (size_t derivative_idx = 0; derivative_idx < RK_size; derivative_idx++) {

                New_State_vector_main[state_idx] -= Step_controller.step * Main_solution_coeff[derivative_idx] * ThreeVelocity_log[state_idx + derivative_idx * 3];
                New_State_vector_embeded[state_idx] -= Step_controller.step * Embedded_solution_coeff[derivative_idx] * ThreeVelocity_log[state_idx + derivative_idx * 3];

            }

            state_error[state_idx] = New_State_vector_main[state_idx] - New_State_vector_embeded[state_idx];

        }

        Step_controller.update_state_errors(New_State_vector_main, state_error, this->s_Hotspot_params.e_Position_integrator, 3);

        if (Step_controller.current_err < 1.0 or !Step_controller.Parameters.Use_adaptive_step) {

            Continue_integration = true;
            Integration_count++;

        }
        else {

            Continue_integration = false;

        }

        Step_controller.update_step(New_State_vector_main[e_r], false);

        if (Continue_integration) {

            Coord_time += Step_controller.step;

            memcpy(Position, New_State_vector_main, 3 * sizeof(double));
            memcpy(this->Hotspot_position_log.get() + Integration_count * 3, Position, 3 * sizeof(double));
            this->Coord_time_log[Integration_count] = Coord_time;
        }

    }

    std::unique_ptr<double[]> Hotspot_position_log_formatted[3];

    for (size_t idx = 0; idx < 3; idx++) {

        Hotspot_position_log_formatted[idx] = std::make_unique<double[]>(Integration_count + 1);

    }

    for (size_t log_idx = 0; log_idx < Integration_count + 1; log_idx++) {

        for (int component_idx = 0; component_idx < 3; component_idx++) {

            Hotspot_position_log_formatted[component_idx][Integration_count - log_idx] = this->Hotspot_position_log[component_idx + log_idx * 3];

        }
    }

    for (size_t idx = 0; idx < 3; idx++) {

        this->p_Hotspot_position_spline_instance[idx] = gsl_spline_alloc(gsl_interp_cspline, Integration_count + 1);
        gsl_spline_init(this->p_Hotspot_position_spline_instance[idx], this->Coord_time_log.get(), Hotspot_position_log_formatted[idx].get(), Integration_count + 1);

    }

    this->p_Spline_accelerator = gsl_interp_accel_alloc();

}

double* const Hotspot_model_type::get_hotspot_velocity(const double* const Local_State_Vector) {

    double Hotspot_State_Vector[e_Dynamic_state_size]{};

    Hotspot_State_Vector[e_r] = this->Current_Position.Distance;
    Hotspot_State_Vector[e_theta] = this->Current_Position.Inclination;
    Hotspot_State_Vector[e_phi] = this->Current_Position.Azimuth;

    Metric_type s_dr_Metric_center = this->p_Spacetime->get_dr_local_metric(Hotspot_State_Vector);
    Metric_type s_Metric = this->p_Spacetime->get_local_metric(Local_State_Vector);
    
    /* = References for the sake of readability = */
    const auto& dr_gc = s_dr_Metric_center.Metric;
    const auto& g = s_Metric.Metric;

    /* ========================================== */

    if (e_Circular_fixed_rate != this->s_Hotspot_params.Velocity_profile_type) {

        throw std::runtime_error("Invalid hotspot velocity profile!");

    }

    const double Omega = (-dr_gc[e_t][e_phi] + sqrt(dr_gc[e_t][e_phi] * dr_gc[e_t][e_phi] - dr_gc[e_t][e_t] * dr_gc[e_phi][e_phi])) / dr_gc[e_phi][e_phi];
    const double Normalization = g[e_t][e_t] + 2 * g[e_t][e_phi] * Omega + g[e_phi][e_phi] * Omega * Omega;

    if (Normalization > 0) { 
        
        /* This means that no hotspot with an angular velocity omega can exist at the current ray point */

        this->Velocity_validity_flag = false;

    }
    else {

        this->Velocity_validity_flag = true;

        this->Current_Velocity[e_t] = sqrt(-1.0 / Normalization);
        this->Current_Velocity[e_r] = 0.0;
        this->Current_Velocity[e_theta] = 0.0;
        this->Current_Velocity[e_phi] = this->Current_Velocity[e_t] * Omega;

    }

    return this->Current_Velocity;

}

Hotspot_position_type Hotspot_model_type::get_hotspot_position(const double Coord_time) {

    if (Coord_time - this->s_Hotspot_params.Profile_params.Injection_time < 0 or 
        Coord_time - this->s_Hotspot_params.Profile_params.Injection_time > this->s_Hotspot_params.Profile_params.Lifetime) {

        memset(&this->Current_Position, 0, sizeof(Hotspot_position_type));

        this->Current_Position.Validity_flag = false;
   
    }
    else {

        this->Current_Position.Distance = gsl_spline_eval(this->p_Hotspot_position_spline_instance[e_r - 1], Coord_time, this->p_Spline_accelerator);
        this->Current_Position.Inclination = gsl_spline_eval(this->p_Hotspot_position_spline_instance[e_theta - 1], Coord_time, this->p_Spline_accelerator);
        this->Current_Position.Azimuth = gsl_spline_eval(this->p_Hotspot_position_spline_instance[e_phi - 1], Coord_time, this->p_Spline_accelerator);

        double sin_hotspot_inclination = sin(this->Current_Position.Inclination);

        this->Current_Position.x = this->Current_Position.Distance * sin_hotspot_inclination * cos(this->Current_Position.Azimuth);
        this->Current_Position.y = this->Current_Position.Distance * sin_hotspot_inclination * sin(this->Current_Position.Azimuth);
        this->Current_Position.z = this->Current_Position.Distance * cos(this->Current_Position.Inclination);

        this->Current_Position.Validity_flag = true;
    }

    return this->Current_Position;

}

double Hotspot_model_type::get_hotspot_profile(const Hotspot_profile_f_args_type* const p_Profile_parameters,
                                               Profile_enums e_Profile_type) const {

    double exponent_term{};

    switch (e_Profile_type) {

    case e_Gaussian:

        return exp(-pow((p_Profile_parameters->Gaussian_variable - p_Profile_parameters->Gaussian_mean) / p_Profile_parameters->Gaussian_spread, 2) / 2);

    case e_Spherical:

        if (p_Profile_parameters->Distance_from_sphere_center < p_Profile_parameters->Sphere_radius) { return 1.0; }
        else { return 0.0; }

    case e_Hybrid_power_gaussian:

        exponent_term = exp(-pow((p_Profile_parameters->Gaussian_variable - p_Profile_parameters->Gaussian_mean) / p_Profile_parameters->Gaussian_spread, 2) / 2);

        return pow(p_Profile_parameters->Power_law_scale / p_Profile_parameters->Power_law_variable, p_Profile_parameters->Power_law_power) * exponent_term;

    default: throw std::runtime_error("Unsupported hotspot profile type! \n");

    }

};

void Hotspot_model_type::get_density_and_temperature(const double* const State_Vector,
                                                     Emission_medium_state_type* const p_Emission_medium_state) {

    Hotspot_position_type Hotspot_position = this->get_hotspot_position(State_Vector[e_t]);

    if (not Hotspot_position.Validity_flag) {

        p_Emission_medium_state->Density = 0;
        p_Emission_medium_state->Temperature = 0;

        return;

    }

    const double& photon_r  = State_Vector[e_r];
    double sin_photon_theta = sin(State_Vector[e_theta]);

    const double x_photon = photon_r * sin_photon_theta * cos(State_Vector[e_phi]);
    const double y_photon = photon_r * sin_photon_theta * sin(State_Vector[e_phi]);
    const double z_photon = photon_r * cos(State_Vector[e_theta]);

    const double Distance_to_hotspot_center = sqrt((Hotspot_position.x - x_photon) * (Hotspot_position.x - x_photon)
                                                 + (Hotspot_position.y - y_photon) * (Hotspot_position.y - y_photon)
                                                 + (Hotspot_position.z - z_photon) * (Hotspot_position.z - z_photon));

    Hotspot_profile_f_args_type Profile_prameters{};

    /* ======================= The spatial part of the density profile ======================= */

    Profile_prameters.Gaussian_variable = Distance_to_hotspot_center;

    Profile_prameters.Gaussian_spread = this->s_Hotspot_params.Profile_params.Density_gaussian_spread;
    Profile_prameters.Gaussian_mean   = 0.0;

    Profile_prameters.Sphere_radius = this->s_Hotspot_params.Profile_params.Radius;
    Profile_prameters.Distance_from_sphere_center = Distance_to_hotspot_center;

    Profile_prameters.Power_law_variable = State_Vector[e_r];
    Profile_prameters.Power_law_power = this->s_Hotspot_params.Profile_params.Density_power_law_power;
    Profile_prameters.Power_law_scale = this->s_Hotspot_params.Profile_params.Density_power_law_scale;

    double Spatial_profile = this->get_hotspot_profile(&Profile_prameters, this->s_Hotspot_params.Density_profile_type);

    /* ======================= The temporal part of the density profile ======================= */

    Profile_prameters.Gaussian_variable = State_Vector[e_t];
    Profile_prameters.Gaussian_spread = this->s_Hotspot_params.Profile_params.Temporal_gaussian_spread;
    Profile_prameters.Gaussian_mean   = -this->s_Hotspot_params.Profile_params.Rel_t_at_max_density;

    double Temporal_profile = this->get_hotspot_profile(&Profile_prameters, e_Gaussian);

    /* ======================= =============================== ======================= */

    p_Emission_medium_state->Density = this->s_Hotspot_params.Electron_density_scale * Spatial_profile * Temporal_profile;
    
    if (isnan(p_Emission_medium_state->Density) or isinf(p_Emission_medium_state->Density) or p_Emission_medium_state->Density < 0.0) {

        throw std::runtime_error(std::format("Invalid hotspot density profile: {} \n", p_Emission_medium_state->Density));

    }

    /* ======================= The spatial part of the temperature profile ======================= */

    Profile_prameters.Gaussian_variable = Distance_to_hotspot_center;
    Profile_prameters.Gaussian_spread   = this->s_Hotspot_params.Profile_params.Temperature_gaussian_spread;
    Profile_prameters.Gaussian_mean     = 0.0;

    Profile_prameters.Power_law_variable = State_Vector[e_r];
    Profile_prameters.Power_law_power    = this->s_Hotspot_params.Profile_params.Temperature_power_law_power;
    Profile_prameters.Power_law_scale    = this->s_Hotspot_params.Profile_params.Temperature_power_law_scale;

    Spatial_profile = this->get_hotspot_profile(&Profile_prameters, this->s_Hotspot_params.Temperature_profile_type);

    /* ======================= The temporal part of the temperaure profile ======================= */

    /* Currently the temporal profile is the same for both the density and the temperature, 
       so I don't update the param struct. */

    /* ======================= =========================================== ======================= */

    p_Emission_medium_state->Temperature = this->s_Hotspot_params.Electron_temperature_scale * Spatial_profile * Temporal_profile;

    if (isnan(p_Emission_medium_state->Temperature) or isinf(p_Emission_medium_state->Temperature) or p_Emission_medium_state->Temperature < 0) {

        throw std::runtime_error(std::format("Invalid hotspot temperature profile: {} \n", p_Emission_medium_state->Temperature));

    }

}

bool Hotspot_model_type::is_inside_hotspot(const double* const State_Vector, Emission_medium_state_type* const Hotspot_State) {

    if (!this->s_Hotspot_params.Enable_flag) {  return false; }

    this->get_density_and_temperature(State_Vector, Hotspot_State);

    return (Hotspot_State->Density / this->s_Hotspot_params.Electron_density_scale > this->s_Hotspot_params.Threshold_relative_density) and this->Velocity_validity_flag;

}

void Hotspot_model_type::get_magnetic_field(const double* const Local_State_Vector,
                                             const Metric_type* const p_Metric,
                                             Emission_medium_state_type* const Emission_medium_state) const {

    /* ================================================================================================================================================================ *|
    |                                                                                                                                                                    |
    |  The reference for this implementation is https://arxiv.org/pdf/2404.13824v1, expressions (1.54). The desired megnetic field geometry is specified for an          |
    |  Eualrian observer, with covarian 4-velocity n_mu = (-Lapse, 0, 0, 0). Writing the dual Maxwell tensor in terms of the magnetic 4-vector measured by a comoving    |
    |  with  the plasma observer, and his 4-velocity (1.20 - but they have a overall missing minus sign for some reason), one can express the Eulerian magnetic field by |
    |  projecting the *F^mu^nu onto n_mu. Inverting this expression, one obtains the magnetic 4-vector measured by the comoving observer in terms of the one measured by |
    |  the Eulerian observer.                                                                                                                                            |
    |                                                                                                                                                                    |
    * ================================================================================================================================================================= */

    /* ======================= References for the sake of readability ======================= */

    double (&B_eulerian)[4] = Emission_medium_state->Magnetic_fields.B_field_eulerian_frame;
    double (&B_plasma)[4] = Emission_medium_state->Magnetic_fields.B_field_plasma_frame;
    double& B_plasma_norm = Emission_medium_state->Magnetic_fields.B_field_plasma_frame_norm;

    const double& r = Local_State_Vector[e_r];

    const double& Power = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_power;
    const double& B_0 = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_B_0;
    const double& r_0 = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_r_0;

    /* ====================================================================================== */

    B_eulerian[e_t] = 0.0;

    switch (this->s_Hotspot_params.Profile_params.Mag_field_params.e_Mag_field_geometry) {

    case Constant:

        B_eulerian[e_r]     = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_geometry[e_r - 1];
        B_eulerian[e_theta] = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_geometry[e_theta - 1];
        B_eulerian[e_phi]   = this->s_Hotspot_params.Profile_params.Mag_field_params.Mag_field_geometry[e_phi - 1];

        break;

    case Vertical:

        B_eulerian[e_r]     = cos(Local_State_Vector[e_theta]);
        B_eulerian[e_theta] = -sin(Local_State_Vector[e_theta]);
        B_eulerian[e_phi]   = 0;

        break;

    case Toroidal:

        B_eulerian[e_r]     = 0;
        B_eulerian[e_theta] = 0;
        B_eulerian[e_phi]   = 1;

        break;

    default:

        throw std::runtime_error("Unsupported magnetic field geometry!");

    }

    /* --------------------------------------------- Normalize the magnetic vector in the Eularian frame. --------------------------------------------- */

    double Mag_field_eularian_norm{};

    for (int idx = 0; idx < 4; idx++) {

        Mag_field_eularian_norm += B_eulerian[idx] * B_eulerian[idx];

    }

    for (int idx = 0; idx < 4; idx++) {

        B_eulerian[idx] /= sqrt(Mag_field_eularian_norm);

    }

    /* ------------------------------------------------------------------------------------------------------------------------------------------------ */

    const double Lorentz_factor = this->Current_Velocity[e_t] * p_Metric->Lapse_function;

    for (int left_idx = 0; left_idx < 4; left_idx++) {

        for (int right_idx = 0; right_idx < 4; right_idx++) {

            B_plasma[e_t] += p_Metric->Metric[left_idx][right_idx] * this->Current_Velocity[left_idx] * B_eulerian[right_idx] / p_Metric->Lapse_function;
        }

    }

    for (int index = 0; index < 4; index++) {

        B_plasma[index] = (B_eulerian[index] + p_Metric->Lapse_function * B_plasma[e_t] * this->Current_Velocity[index]) / Lorentz_factor;

    }

    switch (this->s_Hotspot_params.Profile_params.Mag_field_params.e_Mag_field_magnitude_profile) {

    case Magnetization_based:

        B_plasma_norm = sqrt(this->s_Hotspot_params.Profile_params.Mag_field_params.Magnetization * Constants::cgs::c_light * Constants::cgs::c_light * Emission_medium_state->Density * Constants::cgs::m_proton * 4 * std::numbers::pi);
        break;

    case Power_law_based:

        B_plasma_norm = B_0 * pow(r_0 / r, Power);
        break;

    default:

        throw std::runtime_error("Unsupported magnetic field magnitude profile for the hotspot!");

    }

}