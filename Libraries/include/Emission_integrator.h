#pragma once

#include "Enumerations.h"
#include "Constants.h"
#include "Integrators.h"
#include "Structs.h"

#include <gsl/gsl_spline.h>

class Emission_Integrator_class {

private:

    Integrator_enums e_Active_rad_transfer_integrator;
    Integrator_enums e_Active_parallel_transport_integrator;

    /* ---------------------- Counters ---------------------- */

    size_t Current_emission_log_idx;
    size_t Current_polarization_log_idx;

    /* ------ Holds a shared pointer to the main results log struct ------ */
    std::shared_ptr<Ray_log_type> p_Ray_log_struct;

    /* ------ Holds a shared pointer to the polarization debug log struct ------ */
    std::shared_ptr<Polarization_debug_type> p_Polarization_debug_struct;

    /* ---------------------------- Pointers to the geodesic spline instance ----------------------------- */

    // The +2 is because I need a spline of the geodesic in both local and global coordinates (so far only the radial coordinate and momentum differs)
    gsl_spline* p_Ray_spline_instance[e_Dynamic_state_size + 2];
    gsl_interp_accel* p_Spline_accelerator;

    /* ------------- These are convenient storage for dynamical states and their derivatives ------------- */

    std::complex<double> Parallel_Transport_RHS_log[RK_Integrator_tables::Table_size * e_Stokes_param_num]{};
    double Rad_Transfer_RHS_log[RK_Integrator_tables::Table_size * e_Stokes_param_num]{};

    std::complex<double> Current_Pol_Vector[e_Stokes_param_num]{};
    double Current_Stokes_Vector[e_Stokes_param_num]{};
    double Current_State_Vector[e_Dynamic_state_size]{};
    double Current_Affine_Param{};

    std::complex<double> Temp_Pol_Vector[e_Stokes_param_num]{};
    double Temp_Stokes_Vector[e_Stokes_param_num]{};

    /* --------------------------------- Internal functions --------------------------------- */

    void Update_emission_log();
    void Update_polarization_log();

    const double* const get_ray_Local_State_Vector(const double Affine_param);

    const double* const get_ray_Global_State_Vector(const double Affine_param);

    void get_Radiative_transfer_RHS(const double* const Emission_Functions,
                                    const double* const Absorbtion_Functions,
                                    const double* const Faraday_Functions,
                                    const double* const Stokes_Vector,
                                    double* const RHS);

    void get_Parallel_Transport_RHS(const double* const Global_State_Vector,
                                    std::complex<double>* Vector_to_transport,
                                    Tensor_type_enums e_Vec_type,
                                    std::complex<double>* const RHS);

    void Get_radiative_transfer_operators(const double* const Absorbtion_functions,
                                          const double* const Faraday_functions,
                                          double const CGS_Step,
                                          double Transfer_Operator[e_Stokes_param_num][e_Stokes_param_num],
                                          double Integrated_Transfer_Operator[e_Stokes_param_num][e_Stokes_param_num]);

    void Run_Analytic_Stokes_Vector_Propagator(const double Start_Affine_Param, const double End_Affine_Param);

    void __Run_Analytic_No_Faraday_conversion_propagator(const double CGS_Step, const Transfer_functions_type* p_Transfer_Functions);

    void __Run_Analytic_Pure_Polarized_Emission_propagator(const double CGS_Step, const Transfer_functions_type* p_Transfer_Functions);

    void __Run_Analytic_No_Absorbtion_propagator(const double CGS_Step, const Transfer_functions_type* p_Transfer_Functions);

    void __Run_Analytic_Unpolarized_Emission_propagator(const double CGS_Step, const Transfer_functions_type* p_Transfer_Functions);

    void Run_Runge_Kutta_Stokes_Vector(const double Start_Affine_Param, const double End_Affine_Param);

public:

    /* ------ Holds a shared pointer to the sim context ----- */
    const Simulation_Context_type* p_Sim_Context;

    Emission_Integrator_class(const Simulation_Context_type* p_Sim_Context, Results_type &p_Ray_results);
    ~Emission_Integrator_class();

    template<typename Vec_type>
    void set_Polarization_Vector(const Vec_type* const Polarization_Vector) {

        /* NOTE: Do not replace this with a memcpy call! */

        for (int idx = 0; idx < e_Stokes_param_num; idx++) {

            this->Current_Pol_Vector[idx] = Polarization_Vector[idx];

        }

    };

    void Map_Stokes_to_Polarization_Vector(const double Stokes_Tetrad[e_Stokes_param_num][e_Stokes_param_num], bool Map_Between_Intermediate);

    void Map_Polarization_Vector_to_Stokes(const double inv_Stokes_Tetrad[e_Stokes_param_num][e_Stokes_param_num], bool Map_Between_Intermediate);

    void normalize_polarization_vector(const double Affine_param);

    void Propagate_Stokes_Vector(const double Start_Affine_Param, const double End_Affine_Param);

    void Propagate_Polarization_Vector(const double Start_Affine_Param, const double End_Affine_Param, const Tensor_type_enums Vec_type);

    const double* const get_current_Stokes_Vector() const;

    const std::complex<double>* const get_current_Polarization_Vector() const;

};