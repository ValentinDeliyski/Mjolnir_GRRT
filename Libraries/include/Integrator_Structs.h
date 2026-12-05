#pragma once
#include <Enumerations.h>

struct Step_Controller_parameters_type {

    /*! @brief The integral gain of the PID controller for the explicit Runge-Kutta integrator. */
    double RK_PID_gain_I{};

    /*! @brief The proportional gain of the PID controller for the explicit Runge-Kutta integrator. */
    double RK_PID_gain_P{};

    /*! @brief The derivative gain of the PID controller for the explicit Runge-Kutta integrator. */
    double RK_PID_gain_D{};

    /*! @brief The k1 gain of the Gustafsson controller for the explicit Runge-Kutta integrator. */
    double RK_Gustafsson_k1{};

    /*! @brief The k2 gain of the Gustafsson controller for the explicit Runge-Kutta integrator. */
    double RK_Gustafsson_k2{};

    /*! @brief The maximum allowed relative step increase. */
    double Max_rel_step_increase{};

    /*! @brief The minimum allowed relative step increase. */
    double Min_rel_step_increase{};

    /*! @brief The initial stepsize. */
    double Init_stepzie{};

    /*! @brief The Maximum allowed stepsize, when using the adaptive integrator. Also the constant value for the fixed step. */
    double Max_upper_stepsize{};

    double Min_upper_stepsize{};

    /*! @brief A multiplicative factor forr the integration step in the range (0, 1] that makes the integrator more stable. */
    double Safety_1{};

    /*! @brief A additive factor <<1 that ensures no "division by 0" problems occur when calculating the new stepsizes. */
    double Safety_2{};

    /*! @brief Enum that decides weather to use an adaptive step (with the selected step controller), or a fixed one, determined by the initial step. */
    bool Use_adaptive_step{};

    /*! @brief Enum that decides which step controller to use. */
    Step_controller_type_enums Controller_type{};

    /*! @brief The adaptive explicit Kunge-Kutta integrator absolute error threshold parameter. */
    double RK_abs_accuracy{};

    /*! @brief The adaptive explicit Kunge-Kutta integrator relative error threshold parameter. */
    double RK_rel_accuracy{};

    double Dist_to_Observer{};

    double Dist_at_min_upper_stepsize{};

    double Max_step_b_coeff{};

    double Max_step_inisde_emission_medium{};

};

struct Integrator_parameters_type {

    Step_Controller_parameters_type Geodesic_Step_Controller_Params;

    /*! @brief The Maximum allowed affine parameter value, before terminating the integration.
        NOTE: This is taken by absolute value. */
    double Max_affine_param{};

    /*! @brief The maximum allowed (accepted) integration steps. */
    size_t Max_integration_count{};

    /*! @brief Enum that selects which radiative transfer integrator to use. */
    Integrator_enums e_Radiative_transfer_integrator{};

    /*! @brief Enum that selects which radiative transfer integrator to use. */
    Integrator_enums e_Parallel_transport_integrator{};

    /*! @brief Enum that selects which geodesic integrator to use. */
    Integrator_enums e_Active_geodesic_integrator{};

    bool Propagate_optical_depth;

};
