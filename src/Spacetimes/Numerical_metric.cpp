#include "Spacetimes.h"

Numerical_metric::Numerical_metric(const Metric_parameters_type* const p_Metric_Parameters) {

    if (isnan(p_Metric_Parameters->Scattering_radius) or isinf(p_Metric_Parameters->Scattering_radius) or p_Metric_Parameters->Scattering_radius < 0) {

        throw std::runtime_error(std::format("Invalid value for the scattering radius: {}", p_Metric_Parameters->Scattering_radius));

    }

    if (isnan(p_Metric_Parameters->Min_distance_to_singular_point) or isinf(p_Metric_Parameters->Min_distance_to_singular_point)) {

        throw std::runtime_error(std::format("Invalid value for the distance to the throat: {}", p_Metric_Parameters->Min_distance_to_singular_point));

    }

    this->Min_distance_to_singular_point = p_Metric_Parameters->Min_distance_to_singular_point;
    this->Scattering_radius = p_Metric_Parameters->Scattering_radius;

    this->Parameters = p_Metric_Parameters->Numerical_metric_params;

   if (this->Parameters.e_Spline_type == Spline_selection_enums::GSL_linear) {

       this->Spline_instance_exp_2F_0 = gsl_spline2d_alloc(gsl_interp2d_bilinear, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_exp_2F_1 = gsl_spline2d_alloc(gsl_interp2d_bilinear, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_exp_2F_2 = gsl_spline2d_alloc(gsl_interp2d_bilinear, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_W = gsl_spline2d_alloc(gsl_interp2d_bilinear, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);

   }
   else {

       this->Spline_instance_exp_2F_0 = gsl_spline2d_alloc(gsl_interp2d_bicubic, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_exp_2F_1 = gsl_spline2d_alloc(gsl_interp2d_bicubic, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_exp_2F_2 = gsl_spline2d_alloc(gsl_interp2d_bicubic, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);
       this->Spline_instance_W = gsl_spline2d_alloc(gsl_interp2d_bicubic, this->Parameters.Radial_grid_size, this->Parameters.Theta_grid_size);

   }

   this->Radial_interp_accelerator = gsl_interp_accel_alloc();
   this->Theta_interp_accelerator = gsl_interp_accel_alloc();

   gsl_spline2d_init(this->Spline_instance_exp_2F_0,
                     this->Parameters.Compactified_radial_grid, 
                     this->Parameters.Theta_grid, 
                     this->Parameters.Raw_F_0_data, 
                     this->Parameters.Radial_grid_size, 
                     this->Parameters.Theta_grid_size);

   gsl_spline2d_init(this->Spline_instance_exp_2F_1,
                     this->Parameters.Compactified_radial_grid,
                     this->Parameters.Theta_grid,
                     this->Parameters.Raw_F_1_data,
                     this->Parameters.Radial_grid_size,
                     this->Parameters.Theta_grid_size);

   gsl_spline2d_init(this->Spline_instance_exp_2F_2,
                     this->Parameters.Compactified_radial_grid,
                     this->Parameters.Theta_grid,
                     this->Parameters.Raw_F_2_data,
                     this->Parameters.Radial_grid_size,
                     this->Parameters.Theta_grid_size);

   gsl_spline2d_init(this->Spline_instance_W,
                     this->Parameters.Compactified_radial_grid,
                     this->Parameters.Theta_grid,
                     this->Parameters.Raw_W_data,
                     this->Parameters.Radial_grid_size,
                     this->Parameters.Theta_grid_size);

   if (Compactification_scheme_enums::e_NS_scheme == this->Parameters.e_Compactificaton_type) {

       this->e_Surface_type = Object_surface_type_enums::e_Interpolant_r_theta;

       this->Spline_instance_Stellar_Surface = gsl_spline_alloc(gsl_interp_cspline, this->Parameters.Surface_grid_size);

       gsl_spline_init(this->Spline_instance_Stellar_Surface,
                       this->Parameters.Raw_Surface_mu_coord,
                       this->Parameters.Raw_Surface_compactified_coord,
                       this->Parameters.Surface_grid_size);

       this->Surface_interp_accelerator = gsl_interp_accel_alloc();
   }
   else {

       this->e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;
       this->Spline_instance_Stellar_Surface = nullptr;
       this->Surface_interp_accelerator = nullptr;

   }

}

Numerical_metric::~Numerical_metric() {

    gsl_spline2d_free(this->Spline_instance_exp_2F_0);
    gsl_spline2d_free(this->Spline_instance_exp_2F_1);
    gsl_spline2d_free(this->Spline_instance_exp_2F_2);
    gsl_spline2d_free(this->Spline_instance_W);

    gsl_spline_free(this->Spline_instance_Stellar_Surface);

    gsl_interp_accel_free(this->Radial_interp_accelerator);
    gsl_interp_accel_free(this->Theta_interp_accelerator);
    gsl_interp_accel_free(this->Surface_interp_accelerator);

    delete this->Parameters.Raw_F_0_data;
    delete this->Parameters.Raw_F_1_data;
    delete this->Parameters.Raw_F_2_data;
    delete this->Parameters.Raw_W_data;

    delete this->Parameters.Compactified_radial_grid;
    delete this->Parameters.Theta_grid;

    delete this->Parameters.Raw_Surface_compactified_coord;
    delete this->Parameters.Raw_Surface_mu_coord;

}

double Numerical_metric::compactify_radial_coordinate(const double r) const {

    double x_uncompactified = 0.0;

    switch (this->Parameters.e_Compactificaton_type) {

    case Compactification_scheme_enums::e_BH_scheme:

        /* Comute the shifted coordinate that the paper (http://gravitation.web.ua.pt/node/416) uses in the numerical implementation (they label this little "x"). */
        x_uncompactified = sqrt(r * r - this->Parameters.Horizon_radius * this->Parameters.Horizon_radius);      
        break;

    case Compactification_scheme_enums::e_NS_scheme:

        x_uncompactified = r / this->Parameters.Star_radius;
        break;

    default:

        throw std::runtime_error("Unsupported compactification scheme of the radial coordinate in Numerical_metric::compactify_radial_coordinate()!");

    }

    return x_uncompactified / (1. + x_uncompactified);

}

double Numerical_metric::decompactify_radial_coordinate(const double x) const {

    const double x_uncompactified = x / (1. - x);

    switch (this->Parameters.e_Compactificaton_type) {

    case Compactification_scheme_enums::e_BH_scheme:

       return sqrt(x_uncompactified * x_uncompactified + this->Parameters.Horizon_radius * this->Parameters.Horizon_radius);


    case Compactification_scheme_enums::e_NS_scheme:

        return x_uncompactified * this->Parameters.Star_radius;

    default:

        throw std::runtime_error("Unsupported compactification scheme of the radial coordinate in Numerical_metric::decompactify_radial_coordinate()!");

    }

}

Numerical_metric_potentials_type Numerical_metric::evaluate_all_gsl_splines(Spline_arguments_type s_Spline_args, Derivative_selector_enums Derivative_selector) const {

    /* -------------------------- Snap the evaluation point back to the grid if it goes outside -------------------------- */

    if (s_Spline_args.Theta_coord > this->Parameters.Theta_grid_max) { s_Spline_args.Theta_coord = this->Parameters.Theta_grid_max; }
    if (s_Spline_args.Theta_coord < this->Parameters.Theta_grid_min) { s_Spline_args.Theta_coord = this->Parameters.Theta_grid_min; }

    if (s_Spline_args.r_coord_compactified > this->Parameters.Radial_grid_max) { 
        
        s_Spline_args.r_coord_compactified = this->Parameters.Radial_grid_max; 
        s_Spline_args.r_coord = this->decompactify_radial_coordinate(s_Spline_args.r_coord_compactified);
    
    }
    if (s_Spline_args.r_coord_compactified < this->Parameters.Radial_grid_min) { 
        
        s_Spline_args.r_coord_compactified = this->Parameters.Radial_grid_min;
        s_Spline_args.r_coord = this->decompactify_radial_coordinate(s_Spline_args.r_coord_compactified);
    
    }

    /* ------------------------------------------------------------------------------------------------------------------- */

    Numerical_metric_potentials_type s_Metric_potentials{};

    switch (Derivative_selector) {

    case Derivative_selector_enums::None:

        s_Metric_potentials.W = gsl_spline2d_eval(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    case Derivative_selector_enums::First_radial_derivative:

        s_Metric_potentials.W = gsl_spline2d_eval_deriv_x(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval_deriv_x(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval_deriv_x(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval_deriv_x(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    case Derivative_selector_enums::First_theta_derivative:

        s_Metric_potentials.W = gsl_spline2d_eval_deriv_y(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval_deriv_y(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval_deriv_y(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval_deriv_y(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    case Derivative_selector_enums::Second_radial_derivative:

        s_Metric_potentials.W = gsl_spline2d_eval_deriv_xx(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval_deriv_xx(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval_deriv_xx(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval_deriv_xx(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    case Derivative_selector_enums::Second_mixed_derivative:

        s_Metric_potentials.W = gsl_spline2d_eval_deriv_xy(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval_deriv_xy(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval_deriv_xy(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval_deriv_xy(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    case Derivative_selector_enums::Second_theta_derivative:

        s_Metric_potentials.W = gsl_spline2d_eval_deriv_yy(this->Spline_instance_W, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_0 = gsl_spline2d_eval_deriv_yy(this->Spline_instance_exp_2F_0, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_1 = gsl_spline2d_eval_deriv_yy(this->Spline_instance_exp_2F_1, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);
        s_Metric_potentials.exp_2F_2 = gsl_spline2d_eval_deriv_yy(this->Spline_instance_exp_2F_2, s_Spline_args.r_coord_compactified, s_Spline_args.Theta_coord, this->Radial_interp_accelerator, this->Theta_interp_accelerator);

        break;

    }

    return s_Metric_potentials;

}

Numerical_metric_potentials_type Numerical_metric::compute_metric_components_from_spline(Spline_arguments_type s_Spline_args, Derivative_selector_enums Derivative_selector) const {

    Numerical_metric_potentials_type temp_Potentials_1{};
    Numerical_metric_potentials_type temp_Potentials_2{};
    Numerical_metric_potentials_type temp_Potentials_3{};

    Numerical_metric_potentials_type Corrected_Potentials{};

    double derivative_correction_factor_1 = 1.0;
    double derivative_correction_factor_2 = 1.0;
    double derivative_correction_factor_3 = 1.0;
    double derivative_correction_factor_4 = 1.0;
    double derivative_correction_factor_5 = 1.0;

    switch (Derivative_selector) {

    case First_radial_derivative:

        Corrected_Potentials = this->evaluate_all_gsl_splines(s_Spline_args, Derivative_selector);

        /* ------- This is correcting by the factor d(x_compactified)/d(x_uncompactified) ------- */
        derivative_correction_factor_1 *= (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified);

        /* ------- This is correcting by the factor d(x_uncompactified)/d(r) 
                   NOTE: This depends on the compactification scheme. ------- */
        switch (this->Parameters.e_Compactificaton_type) {

        case Compactification_scheme_enums::e_BH_scheme:

            derivative_correction_factor_1 *= s_Spline_args.r_coord * (1 - s_Spline_args.r_coord_compactified) / s_Spline_args.r_coord_compactified;
            break;

        case Compactification_scheme_enums::e_NS_scheme:

            derivative_correction_factor_1 *= 1 / this->Parameters.Star_radius;
            break;

        default:

            throw std::runtime_error("Unsupported compactification scheme of the radial coordinate in Numerical_metric::compute_metric_components_from_spline()!");

        }
     
        Corrected_Potentials.exp_2F_0 *= derivative_correction_factor_1;
        Corrected_Potentials.exp_2F_1 *= derivative_correction_factor_1;
        Corrected_Potentials.exp_2F_2 *= derivative_correction_factor_1;
        Corrected_Potentials.W   *= derivative_correction_factor_1;

        return Corrected_Potentials;

    case First_theta_derivative:

        return this->evaluate_all_gsl_splines(s_Spline_args, Derivative_selector);

    case Second_radial_derivative:

        temp_Potentials_1 = this->evaluate_all_gsl_splines(s_Spline_args, Second_radial_derivative);
        temp_Potentials_2 = this->evaluate_all_gsl_splines(s_Spline_args, First_radial_derivative);
        temp_Potentials_3 = temp_Potentials_2;

        /* ------- This is correcting by the factor d(x_compactified)/d(x_uncompactified) ------- */
        derivative_correction_factor_2 = (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified);

        /* ------- This is correcting by the factor d(x_uncompactified)/d(r)
                   NOTE: This depends on the compactification scheme. ------- */
        switch (this->Parameters.e_Compactificaton_type) {

        case Compactification_scheme_enums::e_BH_scheme:

            derivative_correction_factor_3 *= s_Spline_args.r_coord * (1 - s_Spline_args.r_coord_compactified) / s_Spline_args.r_coord_compactified;
            break;

        case Compactification_scheme_enums::e_NS_scheme:

            derivative_correction_factor_3 *= 1 / this->Parameters.Star_radius;
            break;

        default:

            throw std::runtime_error("Unsupported compactification scheme of the radial coordinate in Numerical_metric::compute_metric_components_from_spline()!");

        }

        /* ------- This is correcting by the factor d^2(dx_compactified)/d(x_uncompactified)^2 ------- */
        derivative_correction_factor_4 = -2 * (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified);

        /* ------- This is correcting by the factor d^2(dx_uncompactified)/d(r)^2
                   NOTE: This depends on the compactification scheme. ------- */
        switch (this->Parameters.e_Compactificaton_type) {

        case Compactification_scheme_enums::e_BH_scheme:

            derivative_correction_factor_5 = -s_Spline_args.r_coord * s_Spline_args.r_coord * (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified) * (1 - s_Spline_args.r_coord_compactified) / s_Spline_args.r_coord_compactified / s_Spline_args.r_coord_compactified / s_Spline_args.r_coord_compactified;
            derivative_correction_factor_5 += (1 - s_Spline_args.r_coord_compactified) / s_Spline_args.r_coord_compactified;
            break;

        case Compactification_scheme_enums::e_NS_scheme:

            derivative_correction_factor_5 = 0.0;
            break;

        default:

            throw std::runtime_error("Unsupported compactification scheme of the radial coordinate in Numerical_metric::compute_metric_components_from_spline()!");

        }

        temp_Potentials_1.exp_2F_0 *= (derivative_correction_factor_2 * derivative_correction_factor_3) * (derivative_correction_factor_2 * derivative_correction_factor_3);
        temp_Potentials_1.exp_2F_1 *= (derivative_correction_factor_2 * derivative_correction_factor_3) * (derivative_correction_factor_2 * derivative_correction_factor_3);
        temp_Potentials_1.exp_2F_2 *= (derivative_correction_factor_2 * derivative_correction_factor_3) * (derivative_correction_factor_2 * derivative_correction_factor_3);
        temp_Potentials_1.W   *= (derivative_correction_factor_2 * derivative_correction_factor_3) * (derivative_correction_factor_2 * derivative_correction_factor_3);

        temp_Potentials_2.exp_2F_0 *= derivative_correction_factor_4 * derivative_correction_factor_3 * derivative_correction_factor_3;
        temp_Potentials_2.exp_2F_1 *= derivative_correction_factor_4 * derivative_correction_factor_3 * derivative_correction_factor_3;
        temp_Potentials_2.exp_2F_2 *= derivative_correction_factor_4 * derivative_correction_factor_3 * derivative_correction_factor_3;
        temp_Potentials_2.W   *= derivative_correction_factor_4 * derivative_correction_factor_3 * derivative_correction_factor_3;

        temp_Potentials_3.exp_2F_0 *= derivative_correction_factor_2 * derivative_correction_factor_5;
        temp_Potentials_3.exp_2F_1 *= derivative_correction_factor_2 * derivative_correction_factor_5;
        temp_Potentials_3.exp_2F_2 *= derivative_correction_factor_2 * derivative_correction_factor_5;
        temp_Potentials_3.W   *= derivative_correction_factor_2 * derivative_correction_factor_5;

        Corrected_Potentials.exp_2F_0 = temp_Potentials_1.exp_2F_0 + temp_Potentials_2.exp_2F_0 + temp_Potentials_3.exp_2F_0;
        Corrected_Potentials.exp_2F_1 = temp_Potentials_1.exp_2F_1 + temp_Potentials_2.exp_2F_1 + temp_Potentials_3.exp_2F_1;
        Corrected_Potentials.exp_2F_2 = temp_Potentials_1.exp_2F_2 + temp_Potentials_2.exp_2F_2 + temp_Potentials_3.exp_2F_2;
        Corrected_Potentials.W = temp_Potentials_1.W + temp_Potentials_2.W + temp_Potentials_3.W;  

        return Corrected_Potentials;

    default:

        return this->evaluate_all_gsl_splines(s_Spline_args, Derivative_selector);

    }

}

Metric_type Numerical_metric::get_global_metric(const double* const Global_State_Vector) const {

    return this->get_local_metric(Global_State_Vector);

}

Metric_type Numerical_metric::get_local_metric(const double* const Local_State_Vector) const {

    /* -------- The metric antatz is from https://arxiv.org/pdf/1501.04319. -------- */

    /* -------------------------------------------------------------- Evaluate the metric potentials spline -------------------------------------------------------------- */

    Spline_arguments_type s_Spline_args{};

    s_Spline_args.r_coord = Local_State_Vector[e_r];
    s_Spline_args.Theta_coord = Local_State_Vector[e_theta];

    s_Spline_args.r_coord_compactified = compactify_radial_coordinate(Local_State_Vector[e_r]);

    const Numerical_metric_potentials_type s_Potentials = this->compute_metric_components_from_spline(s_Spline_args, None);

    /* ------------------------------------------------------------------------------------------------------------------------------------------------------------------- */

    /* ---- References for the sake of readability ---- */

    const double& W = s_Potentials.W;
    const double& exp_2F_0 = s_Potentials.exp_2F_0;
    const double& exp_2F_1 = s_Potentials.exp_2F_1;
    const double& exp_2F_2 = s_Potentials.exp_2F_2;

    const double sin_theta = sin(Local_State_Vector[e_theta]);
    const double N = 1 - this->Parameters.Horizon_radius / Local_State_Vector[e_r];

    const double& r = Local_State_Vector[e_r];

    /* ------------------------------------------------ */

    Metric_type s_Metric{};

    switch (this->Parameters.e_Anzatz) {

    case e_Anzatz_2:

        s_Metric.Metric[e_t][e_t] = -exp_2F_0 * N + exp_2F_2 * r * r * sin_theta * sin_theta * W * W;
        s_Metric.Metric[e_t][e_phi] = -exp_2F_2 * W * r * r * sin_theta * sin_theta;

        break;

    default:

        s_Metric.Metric[e_t][e_t] = -exp_2F_0 * N + exp_2F_2 * sin_theta * sin_theta * W * W;
        s_Metric.Metric[e_t][e_phi] = -exp_2F_2 * W * r * sin_theta * sin_theta;

        break;

    }

    s_Metric.Metric[e_phi][e_t] = s_Metric.Metric[e_t][e_phi];
    s_Metric.Metric[e_r][e_r] = exp_2F_1 / N;
    s_Metric.Metric[e_theta][e_theta] = exp_2F_1 * r * r;
    s_Metric.Metric[e_phi][e_phi] = exp_2F_2 * r * r * sin_theta * sin_theta;

    s_Metric.Lapse_function = sqrt(-s_Metric.Metric[e_t][e_t] + s_Metric.Metric[e_t][e_phi] * s_Metric.Metric[e_t][e_phi] / s_Metric.Metric[e_phi][e_phi]);
    s_Metric.Shift_function = -s_Metric.Metric[e_t][e_phi] / s_Metric.Metric[e_phi][e_phi];

    return s_Metric;

}

Metric_type Numerical_metric::get_dr_global_metric(const double* const Global_State_Vector) const {

    return this->get_dr_local_metric(Global_State_Vector);

}

Metric_type Numerical_metric::get_dr_local_metric(const double* const Local_State_Vector) const {

    /* -------------------------------------------------------------- Evaluate the metric potentials spline -------------------------------------------------------------- */

    Spline_arguments_type s_Spline_args{};

    s_Spline_args.r_coord = Local_State_Vector[e_r];
    s_Spline_args.Theta_coord = Local_State_Vector[e_theta];

    s_Spline_args.r_coord_compactified = compactify_radial_coordinate(Local_State_Vector[e_r]);

    const Numerical_metric_potentials_type s_Potentials = this->compute_metric_components_from_spline(s_Spline_args, None);
    const Numerical_metric_potentials_type s_dr_Potentials = this->compute_metric_components_from_spline(s_Spline_args, First_radial_derivative);

    /* ------------------------------------------------------------------------------------------------------------------------------------------------------------------- */

    /* ---- References for the sake of readability ---- */

    const double& W = s_Potentials.W;
    const double& exp_2F_0 = s_Potentials.exp_2F_0;
    const double& exp_2F_1 = s_Potentials.exp_2F_1;
    const double& exp_2F_2 = s_Potentials.exp_2F_2;

    const double& dr_W = s_dr_Potentials.W;
    const double& dr_exp_2F_0 = s_dr_Potentials.exp_2F_0;
    const double& dr_exp_2F_1 = s_dr_Potentials.exp_2F_1;
    const double& dr_exp_2F_2 = s_dr_Potentials.exp_2F_2;

    const double& r = Local_State_Vector[e_r];

    const double sin_theta = sin(Local_State_Vector[e_theta]);
    const double N = 1 - this->Parameters.Horizon_radius / r;
    const double dr_N = this->Parameters.Horizon_radius / r / r;

    /* ------------------------------------------------ */

    Metric_type s_dr_Metric{};

    switch (this->Parameters.e_Anzatz) {

    case Numerical_Anzatz_enums::e_Anzatz_2:

        s_dr_Metric.Metric[e_t][e_t] = -dr_N * exp_2F_0 - N * dr_exp_2F_0 + (dr_exp_2F_2 * W * W * r * r + 2 * exp_2F_2 * W * dr_W * r * r + 2 * exp_2F_2 * W * W * r) * sin_theta * sin_theta;
        s_dr_Metric.Metric[e_t][e_phi] = -(dr_exp_2F_2 * W * r * r + exp_2F_2 * dr_W * r * r + 2 * exp_2F_2 * W * r) * sin_theta * sin_theta;

        break;

    default:

        s_dr_Metric.Metric[e_t][e_t] = -dr_N * exp_2F_0 - N * dr_exp_2F_0 + dr_exp_2F_2 * W * W * sin_theta * sin_theta + 2 * exp_2F_2 * W * dr_W * sin_theta * sin_theta;
        s_dr_Metric.Metric[e_t][e_phi] = -(dr_exp_2F_2 * W * r + exp_2F_2 * W + exp_2F_2 * r * dr_W) * sin_theta * sin_theta;

        break;

    }

    s_dr_Metric.Metric[e_phi][e_t] = s_dr_Metric.Metric[e_t][e_phi];
    s_dr_Metric.Metric[e_r][e_r] = dr_exp_2F_1 / N  - dr_N / (N * N) * exp_2F_1;
    s_dr_Metric.Metric[e_theta][e_theta] = 2 * r * exp_2F_1 + r * r * dr_exp_2F_1;
    s_dr_Metric.Metric[e_phi][e_phi] = (2 * r * exp_2F_2 + r * r * dr_exp_2F_2) * sin_theta * sin_theta;

    return s_dr_Metric;

}

Metric_type Numerical_metric::get_dtheta_global_metric(const double* const Global_State_Vector) const {

    return this->get_dtheta_local_metric(Global_State_Vector);

}

Metric_type Numerical_metric::get_dtheta_local_metric(const double* const Local_State_Vector) const {

    /* -------------------------------------------------------------- Evaluate the metric potentials spline -------------------------------------------------------------- */

    Spline_arguments_type s_Spline_args{};

    s_Spline_args.r_coord = Local_State_Vector[e_r];
    s_Spline_args.Theta_coord = Local_State_Vector[e_theta];

    s_Spline_args.r_coord_compactified = compactify_radial_coordinate(Local_State_Vector[e_r]);

    const Numerical_metric_potentials_type s_Potentials = this->compute_metric_components_from_spline(s_Spline_args, None);
    const Numerical_metric_potentials_type s_dtheta_Potentials = this->compute_metric_components_from_spline(s_Spline_args, First_theta_derivative);

    /* ------------------------------------------------------------------------------------------------------------------------------------------------------------------- */

    /* ---- References for the sake of readability ---- */

    const double& W = s_Potentials.W;
    const double& exp_2F_2 = s_Potentials.exp_2F_2;

    const double& dtheta_W = s_dtheta_Potentials.W;
    const double& dtheta_exp_2F_0 = s_dtheta_Potentials.exp_2F_0;
    const double& dtheta_exp_2F_1 = s_dtheta_Potentials.exp_2F_1;
    const double& dtheta_exp_2F_2 = s_dtheta_Potentials.exp_2F_2;

    const double& r = Local_State_Vector[e_r];
    const double& theta = Local_State_Vector[e_theta];

    const double sin_theta = sin(theta);
    const double cos_theta = cos(theta);
    const double N = 1 - this->Parameters.Horizon_radius / r;

    /* ------------------------------------------------- */

    Metric_type s_dtheta_Metric{};

    switch (this->Parameters.e_Anzatz) {

    case Numerical_Anzatz_enums::e_Anzatz_2:

        s_dtheta_Metric.Metric[e_t][e_t] = -N * dtheta_exp_2F_0 + (dtheta_exp_2F_2 * W * W * sin_theta * sin_theta + 2 * exp_2F_2 * W * dtheta_W * sin_theta * sin_theta + 2 * exp_2F_2 * W * W * sin_theta * cos_theta) * r * r;
        s_dtheta_Metric.Metric[e_t][e_phi] = -dtheta_exp_2F_2 * W * r * r * sin_theta * sin_theta - exp_2F_2 * dtheta_W * r * r * sin_theta * sin_theta - 2 * exp_2F_2 * W * r * r * sin_theta * cos_theta;

        break;

    default:

        s_dtheta_Metric.Metric[e_t][e_t] = -N * dtheta_exp_2F_0 + dtheta_exp_2F_2 * W * W * sin_theta * sin_theta + 2 * exp_2F_2 * W * dtheta_W * sin_theta * sin_theta + 2 * exp_2F_2 * W * W * sin_theta * cos_theta;
        s_dtheta_Metric.Metric[e_t][e_phi] = -dtheta_exp_2F_2 * W * r * sin_theta * sin_theta - exp_2F_2 * dtheta_W * r * sin_theta * sin_theta - 2 * exp_2F_2 * W * r * sin_theta * cos_theta;

        break;

    }

    s_dtheta_Metric.Metric[e_phi][e_t] = s_dtheta_Metric.Metric[e_t][e_phi];
    s_dtheta_Metric.Metric[e_r][e_r] = dtheta_exp_2F_1 / N;
    s_dtheta_Metric.Metric[e_theta][e_theta] = r * r * dtheta_exp_2F_1;
    s_dtheta_Metric.Metric[e_phi][e_phi] = r * r * dtheta_exp_2F_2 * sin_theta * sin_theta + 2 * r * r * exp_2F_2 * sin_theta * cos_theta;

    return s_dtheta_Metric;

}

Metric_type Numerical_metric::get_d2r_local_metric(const double* const Local_State_Vector) const {

    /* -------------------------------------------------------------- Evaluate the metric potentials spline -------------------------------------------------------------- */

    Spline_arguments_type s_Spline_args{};

    s_Spline_args.r_coord = Local_State_Vector[e_r];
    s_Spline_args.Theta_coord = Local_State_Vector[e_theta];

    s_Spline_args.r_coord_compactified = compactify_radial_coordinate(Local_State_Vector[e_r]);

    const Numerical_metric_potentials_type s_Potentials = this->compute_metric_components_from_spline(s_Spline_args, None);
    const Numerical_metric_potentials_type s_dr_Potentials = this->compute_metric_components_from_spline(s_Spline_args, First_radial_derivative);
    const Numerical_metric_potentials_type s_d2r_Potentials = this->compute_metric_components_from_spline(s_Spline_args, Second_radial_derivative);

    /* ------------------------------------------------------------------------------------------------------------------------------------------------------------------- */

    /* ---- References for the sake of readability ---- */

    const double& W = s_Potentials.W;
    const double& exp_2F_0 = s_Potentials.exp_2F_0;
    const double& exp_2F_1 = s_Potentials.exp_2F_1;
    const double& exp_2F_2 = s_Potentials.exp_2F_2;

    const double& dr_W = s_dr_Potentials.W;
    const double& dr_exp_2F_0 = s_dr_Potentials.exp_2F_0;
    const double& dr_exp_2F_1 = s_dr_Potentials.exp_2F_1;
    const double& dr_exp_2F_2 = s_dr_Potentials.exp_2F_2;

    const double& d2r_W = s_d2r_Potentials.W;
    const double& d2r_exp_2F_0 = s_d2r_Potentials.exp_2F_0;
    const double& d2r_exp_2F_1 = s_d2r_Potentials.exp_2F_1;
    const double& d2r_exp_2F_2 = s_d2r_Potentials.exp_2F_2;

    const double& r = Local_State_Vector[e_r];
    const double& theta = Local_State_Vector[e_theta];

    const double sin_theta = sin(theta);
    const double N = 1 - this->Parameters.Horizon_radius / r;
    const double dr_N = this->Parameters.Horizon_radius / r / r;
    const double d2r_N = -2 * this->Parameters.Horizon_radius / r / r / r;

    /* ------------------------------------------------ */

    Metric_type s_d2r_Metric{};

    switch (this->Parameters.e_Anzatz) {

    case Numerical_Anzatz_enums::e_Anzatz_2:

        s_d2r_Metric.Metric[e_t][e_t] = -d2r_N * exp_2F_0 - 2 * dr_N * dr_exp_2F_0 - N * d2r_exp_2F_0
                                      + (d2r_exp_2F_2 * W * W * r * r + 4 * dr_exp_2F_2 * W * dr_W * r * r + 4 * dr_exp_2F_2 * W * W * r 
                                          + 2 * exp_2F_2 * dr_W * dr_W * r * r + 2 * exp_2F_2 * W * d2r_W * r * r + 8 * exp_2F_2 * W * dr_W * r + 2 * exp_2F_2 * W * W) * sin_theta * sin_theta;

        s_d2r_Metric.Metric[e_t][e_phi] = -(d2r_exp_2F_2 * W * r * r + 2 * dr_exp_2F_2 * dr_W * r * r + 4 * dr_exp_2F_2 * W * r
                                            + exp_2F_2 * d2r_W * r * r + 4 * exp_2F_2 * dr_W * r + 2 * exp_2F_2 * W) * sin_theta * sin_theta;

        break;

    default:

        s_d2r_Metric.Metric[e_t][e_t] = -d2r_N * exp_2F_0 - 2 * dr_N * dr_exp_2F_0 - N * d2r_exp_2F_0 
                                      + (d2r_exp_2F_2 * W * W + 4 * dr_exp_2F_2 * W * dr_W + 2 * exp_2F_2 * dr_W * dr_W + 2 * exp_2F_2 * W * d2r_W) * sin_theta * sin_theta;
        s_d2r_Metric.Metric[e_t][e_phi] = -(d2r_exp_2F_2 * W * r + 2 * dr_exp_2F_2 * dr_W * r + 2 * dr_exp_2F_2 * W + 2 * exp_2F_2 * dr_W + exp_2F_2 * r * d2r_W) * sin_theta * sin_theta;

        break;

    }

    s_d2r_Metric.Metric[e_phi][e_t] = s_d2r_Metric.Metric[e_t][e_phi];
    s_d2r_Metric.Metric[e_r][e_r] = d2r_exp_2F_1 / N - 2 * dr_exp_2F_1 * dr_N / (N * N) + 2 * exp_2F_1 * dr_N * dr_N / (N * N * N) - exp_2F_1 * d2r_N / (N * N);
    s_d2r_Metric.Metric[e_theta][e_theta] = 2 * exp_2F_1 + 4 * r * dr_exp_2F_1 + r * r * d2r_exp_2F_1;
    s_d2r_Metric.Metric[e_phi][e_phi] = (2 * exp_2F_2 + 4 * r * dr_exp_2F_2 + r * r * d2r_exp_2F_2) * sin_theta * sin_theta;

    return s_d2r_Metric;
}

void Numerical_metric::get_EOM(const double* const State_Vector, double* const Derivatives) {

    memset(Derivatives, 0, e_Dynamic_state_size * sizeof(double));

    const Metric_type Metric = this->get_local_metric(State_Vector);
    const Metric_type dr_Metric = this->get_dr_local_metric(State_Vector);
    const Metric_type dtheta_Metric = this->get_dtheta_local_metric(State_Vector);

    /* ----------- Temporary matrix, used to store intermediate calculations ----------- */
    double temp_matrix[4][4]{};

    double inv_metric[4][4]{};
    invert_metric(inv_metric, Metric.Metric);

    double dr_inv_metric[4][4]{};
    matrix_matrix_multiply(dr_Metric.Metric, inv_metric, temp_matrix);
    matrix_matrix_multiply(inv_metric, temp_matrix, dr_inv_metric);
    
    double dtheta_inv_metric[4][4]{};
    matrix_matrix_multiply(dtheta_Metric.Metric, inv_metric, temp_matrix);
    matrix_matrix_multiply(inv_metric, temp_matrix, dtheta_inv_metric);

    /* ----------- There is a minus sign infront of the whole expression for the derivative of an inverse of a matrix ----------- */
    for (int left_idx = 0; left_idx < 4; left_idx++) {

        for (int right_idx = 0; right_idx < 4; right_idx++) {

            dr_inv_metric[left_idx][right_idx] *= -1;
            dtheta_inv_metric[left_idx][right_idx] *= -1;

        }

    }

    for (int right_idx = 0; right_idx < 4; right_idx++) {

        Derivatives[e_t] += inv_metric[e_t][right_idx] * State_Vector[right_idx + 4];
        Derivatives[e_r] += inv_metric[e_r][right_idx] * State_Vector[right_idx + 4];
        Derivatives[e_theta] += inv_metric[e_theta][right_idx] * State_Vector[right_idx + 4];
        Derivatives[e_phi] += inv_metric[e_phi][right_idx] * State_Vector[right_idx + 4];

        for (int left_idx = 0; left_idx < 4; left_idx++) {

            Derivatives[e_p_r] += -1. / 2 * dr_inv_metric[left_idx][right_idx] * State_Vector[left_idx + 4] * State_Vector[right_idx + 4];
            Derivatives[e_p_theta] += -1. / 2 * dtheta_inv_metric[left_idx][right_idx] * State_Vector[left_idx + 4] * State_Vector[right_idx + 4];

        }

    }

    Derivatives[e_p_t] = 0.0;
    Derivatives[e_p_phi] = 0.0;

}

bool Numerical_metric::Inside_stellar_surface(const double* const State_vector) const {

    return this->compactify_radial_coordinate(State_vector[e_r]) < gsl_spline_eval(this->Spline_instance_Stellar_Surface, fabs(cos(State_vector[e_theta])), this->Surface_interp_accelerator);

}

Integration_status_enums Numerical_metric::check_integration_status(const double* const State_vector) {

    const bool scatter = State_vector[e_r] > this->Scattering_radius and State_vector[e_p_r] < 0;

    if (scatter) { return Integration_status_enums::e_Scattered; }

    bool hit_object = false;
    
    if (Compactification_scheme_enums::e_NS_scheme == this->Parameters.e_Compactificaton_type) {

        hit_object = this->Inside_stellar_surface(State_vector);

    }
    else {

        hit_object = std::fabs(State_vector[e_r] - this->Parameters.Horizon_radius) < this->Min_distance_to_singular_point;

    }
    
    if (hit_object) { return Integration_status_enums::e_Hit_object; }

    return Integration_status_enums::e_Integration_ongoing;

};

void Numerical_metric::Convert_global_to_local_coords(const double* const, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) {

    switch (Entry_to_convert) {

    case Coord_conversion_enums::e_Full_State_Vector:

        memcpy(Local_Vec_to_Convert, Global_Vec_to_Convert, e_Full_state_size * sizeof(double));
        break;

    case Coord_conversion_enums::e_Contravariant_vector:

        memcpy(Local_Vec_to_Convert, Global_Vec_to_Convert, 4 * sizeof(double));
        break;

    case Coord_conversion_enums::e_Covariant_vector:
        memcpy(Local_Vec_to_Convert, Global_Vec_to_Convert, 4 * sizeof(double));
        break;

    case Coord_conversion_enums::e_Coordinates:
        memcpy(Local_Vec_to_Convert, Global_Vec_to_Convert, 4 * sizeof(double));
        break;

    default:

        throw std::runtime_error("Unsupported coordinate conversion type. Something Broke in Convert_global_to_local_coords()!");

    }

}

void Numerical_metric::Convert_local_to_global_coords(const double* const, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) {

    switch (Entry_to_convert) {

    case Coord_conversion_enums::e_Full_State_Vector:

        memcpy(Global_Vec_to_Convert, Local_Vec_to_Convert, e_Full_state_size * sizeof(double));
        break;

    case Coord_conversion_enums::e_Contravariant_vector:

        memcpy(Global_Vec_to_Convert, Local_Vec_to_Convert, 4 * sizeof(double));
        break;

    case Coord_conversion_enums::e_Covariant_vector:
        memcpy(Global_Vec_to_Convert, Local_Vec_to_Convert, 4 * sizeof(double));
        break;

    case Coord_conversion_enums::e_Coordinates:
        memcpy(Global_Vec_to_Convert, Local_Vec_to_Convert, 4 * sizeof(double));
        break;

    default:

        throw std::runtime_error("Unsupported coordinate conversion type. Something Broke in Convert_local_to_global_coords()!");

    }

}

double Numerical_metric::get_surface_point(const double theta) const {

    if (Compactification_scheme_enums::e_NS_scheme == this->Parameters.e_Compactificaton_type) {

        return this->decompactify_radial_coordinate(gsl_spline_eval(this->Spline_instance_Stellar_Surface, fabs(cos(theta)), this->Surface_interp_accelerator));

    }
    else {

        return this->Parameters.Horizon_radius;

    }
}