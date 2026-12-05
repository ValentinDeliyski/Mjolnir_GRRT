#pragma once
#define _USE_MATH_DEFINES

#include "Structs.h"
#include "General_math_functions.h"
#include "General_GR_functions.h"

#include <gsl/gsl_interp2d.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_spline2d.h>

#include <iostream>
#include <format>

class Spacetime_Base_Class {

public:

    Object_surface_type_enums e_Surface_type;

    /* --------------------------------------------------- Metric and its derivatives --------------------------------------------------- */

    virtual Metric_type get_local_metric(const double* const) const  { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_local_metric!"); };

    virtual Metric_type get_dr_local_metric(const double* const) const  { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_dr_local_metric!"); };

    virtual Metric_type get_dtheta_local_metric(const double* const) const  { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_dtheta_local_metric!"); };

    virtual Metric_type get_global_metric(const double* const) const { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_global_metric!"); };

    virtual Metric_type get_dr_global_metric(const double* const) const { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_dr_global_metric!"); };

    virtual Metric_type get_dtheta_global_metric(const double* const) const { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_dtheta_global_metric!"); };

    virtual Metric_type get_d2r_local_metric(const double* const) const  { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_d2r_local_metric!"); };

    /* ------------------------------------------------------ Equations of motion ------------------------------------------------------ */

    virtual void get_EOM(const double* const, double* const) { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_EOM!"); };

    /* ---------------------------------------------- Integration Termination Conditions ----------------------------------------------- */

    virtual Integration_status_enums check_integration_status(const double* const) { throw std::runtime_error("Using Base Spacetime Class. Something Broke in terminate_integration!"); };

    virtual void Convert_global_to_local_coords(const double* const, const double* const, double*, Coord_conversion_enums) { throw std::runtime_error("Using Base Spacetime Class. Something Broke in Convert_global_to_local_coords!"); };

    virtual void Convert_local_to_global_coords(const double* const, const double* const, double*, Coord_conversion_enums) { throw std::runtime_error("Using Base Spacetime Class. Something Broke in Convert_global_to_local_coords!"); };

    virtual double get_surface_point(const double) const { throw std::runtime_error("Using Base Spacetime Class. Something Broke in get_object_characteristic_size!"); };

};

class Kerr_class : public Spacetime_Base_Class {

private:

    double Mass;
    double Spin_Param;
    double Horizon_radius;
    double Scattering_radius;
    double Min_distance_to_singular_point;

public:

    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    Kerr_class(const Metric_parameters_type* const Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class Minkowski_class : public Spacetime_Base_Class {

private:

    double Scattering_radius;

public:

    Minkowski_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class Wormhole_class : public Spacetime_Base_Class {

private:

    double Mass;
    double R_Throat;
    double Spin_Param;
    double Redshift_Param;

    double Affine_param_at_throat_corssing;
    bool Crossed_throat;

    bool Stop_at_Throat;

    double Scattering_radius;
    double Min_distance_to_throat;

public:
    
    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    Wormhole_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Global, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class RBH_class : public Spacetime_Base_Class {

private:

    double Mass;
    double Parameter;

    double Scattering_radius;
    double Min_distance_to_singular_point;
    double Horizon_radius;

public:

    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    RBH_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class JNW_class : public Spacetime_Base_Class {

private:

    double Mass;
    double Gamma;


    bool Scattered_off_singulariy;

    double Scattering_radius;
    double Min_distance_to_singular_point;
    double Horizon_radius;

public:

    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    JNW_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class Gauss_Bonnet_class : public Spacetime_Base_Class {

private:

    double Mass;
    double Gamma;

    double Scattering_radius;
    double Min_distance_to_singular_point;
    double Horizon_radius;

public:

    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    Gauss_Bonnet_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class Black_Hole_w_Dark_Matter_Halo_class : public Spacetime_Base_Class {

private:

    double Mass;
    double Compactness;
    double Halo_Mass;

    double Scattering_radius;
    double Min_distance_to_singular_point;

public:

    Object_surface_type_enums e_Surface_type = Object_surface_type_enums::e_Constant_r_surface;

    Black_Hole_w_Dark_Matter_Halo_class(const Metric_parameters_type* const p_Metric_Parameters);

    /* Metric and its derivatives */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* Equations of motion */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* Integration Termination Conditions */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double) const override;

};

class Numerical_metric : public Spacetime_Base_Class {

private:
    
    Numerical_metric_params_type Parameters;

    double Scattering_radius;
    double Min_distance_to_singular_point;

    gsl_spline2d* Spline_instance_exp_2F_0;
    gsl_spline2d* Spline_instance_exp_2F_1;
    gsl_spline2d* Spline_instance_exp_2F_2;
    gsl_spline2d* Spline_instance_W;

    gsl_spline* Spline_instance_Stellar_Surface;

    gsl_interp_accel* Radial_interp_accelerator;
    gsl_interp_accel* Theta_interp_accelerator;
    gsl_interp_accel* Surface_interp_accelerator;

    /* ------------------------------ Functions that evaluate the cubic B-spline of the metric potentials ------------------------------ */

    Numerical_metric_potentials_type evaluate_all_gsl_splines(Spline_arguments_type s_Spline_args, Derivative_selector_enums Derivative_selector) const;
    Numerical_metric_potentials_type compute_metric_components_from_spline(Spline_arguments_type s_Splnie_args, Derivative_selector_enums Derivative_selector) const;

    double compactify_radial_coordinate(const double r) const;
    double decompactify_radial_coordinate(const double x) const;

    bool Inside_stellar_surface(const double* const State_Vector) const;

public:

    Object_surface_type_enums e_Surface_type;

    Numerical_metric(const Metric_parameters_type* const p_Metric_Parameters);
    ~Numerical_metric();

    /* --------------------------------------------- Metric and its derivatives --------------------------------------------- */

    Metric_type get_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dr_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_dtheta_local_metric(const double* const Local_State_Vector) const override;
    Metric_type get_d2r_local_metric(const double* const Local_State_Vector) const override;

    Metric_type get_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dr_global_metric(const double* const Global_State_Vector) const override;
    Metric_type get_dtheta_global_metric(const double* const Global_State_Vector) const override;

    /* ------------------------------------------------------ Equations of motion ------------------------------------------------------ */

    void get_EOM(const double* const State_vector, double* const Derivatives) override;

    /* ---------------------------------------------- Integration Termination Conditions ----------------------------------------------- */

    Integration_status_enums check_integration_status(const double* const State_vector) override;

    void Convert_global_to_local_coords(const double* const State_Vector_Global, const double* const Global_Vec_to_Convert, double* Local_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    void Convert_local_to_global_coords(const double* const State_Vector_Local, const double* const Local_Vec_to_Convert, double* Global_Vec_to_Convert, Coord_conversion_enums Entry_to_convert) override;

    double get_surface_point(const double theta) const;

};

class Observer_class {

private:

    Observer_parameters_type obs_params;
    double obs_velocity[4];
    double fiducial_obs_velocity[4];

public:

    Observer_class(Simulation_Context_type* p_Sim_Context);

    Observer_parameters_type get_parameters() const;

    const double* const get_obs_velocity() const;

    double* const get_fiducial_obs_velocity(Metric_type* p_Metric);

};