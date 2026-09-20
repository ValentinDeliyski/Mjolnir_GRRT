import sys
import os

from Support_functions.Parsers import Units_class
import xml.etree.cElementTree as ET
import xml.dom.minidom
import os
from numpy import pi, sqrt

""" Add the parent directory of this file to the search path, 
    so this script can be ran from the "Utilities" folder """
    
parent_directory = os.path.abspath('...')
sys.path.append(parent_directory)

class NT_disk_params_class():
    
    __slots__ = ("r_in", 
                 "r_out", 
                 "Mag_field_geometry_r",
                 "Mag_field_geometry_theta",
                 "Mag_field_geometry_phi")

class Numerical_disk_params_class():
    
    __slots__ = ("Numerical_XML_path", "Spline_type")

class Colab_test_1_disk_params_class():
    
    __slots__ = ("Density_scale_factor",
                 
                 "Radial_scale", 
                 "Vertical_scale",
                 
                 "Magnetization",
                 "Mag_field_geometry",
                 
                 "Mag_field_geometry_r",
                 "Mag_field_geometry_theta",
                 "Mag_field_geometry_phi",
                 
                 "Mag_field_magnitude_profile",
                 "Mag_field_magnitude_scale",
                 "Mag_field_radial_scale",
                 "Mag_field_power")

class Common_RIAF_disk_params_class():
    
    __slots__ = ("Density_scale_factor",
                 "Temperature_scale_factor",
                 
                 "Opening_angle",
                 
                 "Density_power_law_scale",
                 "Density_power_law_power",
                 
                 "Temperature_power_law_scale",
                 "Temperature_power_law_power",
                 
                 "Density_cutoff_radius",
                 "Density_cutoff_scale",
                 "Temperature_cutoff_radius",
                 "Temperature_cutoff_scale",
                 
                 "Magnetization",
                 "Mag_field_geometry",
                 
                 "Mag_field_geometry_r",
                 "Mag_field_geometry_theta",
                 "Mag_field_geometry_phi",
                 
                 "Mag_field_magnitude_profile",
                 "Mag_field_magnitude_scale",
                 "Mag_field_radial_scale",
                 "Mag_field_power")

class Geodesic_Integrator():

    __slots__ = ("init_stepsize",
                 "RK_abs_accuracy", 
                 "RK_rel_accuracy", 
                 "ESDIRK54_abs_accuracy", 
                 "ESDIRK54_rel_accuracy", 
                 "Step_controller_type",
                 "step_controller_safety_factor_1",
                 "step_controller_safety_factor_2",
                 "RK_PID_controller_I_gain",
                 "RK_PID_controller_P_gain",
                 "RK_PID_controller_D_gain",
                 "ESDIRK54_PID_controller_I_gain",
                 "ESDIRK54_PID_controller_P_gain",
                 "ESDIRK54_PID_controller_D_gain",
                 "Max_rel_step_increase",
                 "Min_rel_step_increase",
                 "RK_Gustafsson_controller_k_1", 
                 "RK_Gustafsson_controller_k_2", 
                 "ESDIRK54_Gustafsson_controller_k_1", 
                 "ESDIRK54_Gustafsson_controller_k_2", 
                 "max_integration_count",
                 "max_affine_parameter",
                 "use_adaptive_step",
                 "max_upper_stepsize",
                 "min_upper_stepsize",
                 "max_step_b_coeff",
                 "dist_at_min_upper_stepsize",
                 "Integrator_type",
                 "Max_step_in_emission_medium",
                 "Propagate_optical_depth")
    
class Emission_Integrator():

    __slots__ = ("Rad_Transfer_Integrator_type",
                 "Parallel_Transport_Integrator_type")

class Disk_model():

    __slots__ = ("Enabled_flag",
                 "r_ISCO",
                 "Ang_momentum_below_ISCO",
                 "Ang_momentum_exponent",
                 "Max_density",
                 "Ensamble_type",
                 "Disk_Model",
                 "Velocity_profile",
                 "Threshold_relative_density",
                 
                 "NT_disk_params",
                 "Numerical_disk_params",
                 "Colab_test_1_disk_params",
                 "Common_RIAF_disk_params")
    
    NT_disk_params: NT_disk_params_class
    Numerical_disk_params: Numerical_disk_params_class
    Colab_test_1_disk_params: Colab_test_1_disk_params_class
    Common_RIAF_disk_params: Common_RIAF_disk_params_class
    
class Hotspot_model():

    __slots__ = ("Enabled_flag",
                 "Ensamble_type",
                 "Density_profile",
                 "Temperature_profile",
                 "Velocity_profile",
                 
                 "Density_scale_factor",
                 "Density_spread",
                 "Density_power_law_power",
                 "Density_power_law_scale",
                 
                 "Temperature_scale_factor",
                 "Temperature_spread",
                 "Temperature_power_law_power",
                 "Temperature_power_law_scale",
                 
                 "Radius",
                 
                 "Mag_field_geometry_r",
                 "Mag_field_geometry_theta",
                 "Mag_field_geometry_phi",
                 "Mag_field_magnitude_scale",
                 "Mag_field_power",
                 "Mag_field_radial_scale",
                 "Mag_field_geometry",
                 "Mag_field_magnitude_profile",
                 
                 "Temporal_spread",
                 "Coord_time_at_max",
                 "Distance",
                 "Inclination",
                 "Azimuth",
                 "Magnetization",
                 "Threshold_relative_density")

class Metric_parameters():

    __slots__ = ("Mass",
                 "Spin",
                 "Horizon_radius",
                 "WH_redshift",
                 "WH_r_throat", 
                 "WH_stop_at_throat",
                 "RBH_param", 
                 "JNW_gamma", 
                 "EGB_gamma", 
                 "Halo_compactness", 
                 "Halo_mass",
                 "Metric_type", 
                 "Numerical_metric_spline_type",
                 "Numerical_metric_spline_path",
                 "Numerical_stellar_surface_path",
                 "Numerical_metric_anzatz_type",
                 "Numerical_metric_compactification_type",
                 "Distance_to_singular_point",
                 "Scattering_radius")

class Observer():

    __slots__ = ("Init_time",
                 "Distance",
                 "Inclination",
                 "Azimuth",
                 "Cam_rotation_angle",
                 "Image_y_min",
                 "Image_y_max",
                 "Image_x_min",
                 "Image_x_max",
                 "Image_y_angle_min",
                 "Image_y_angle_max", 
                 "Image_x_angle_min", 
                 "Image_x_angle_max", 
                 "Use_angular_coords",
                 "Resolution_y",
                 "Resolution_x",
                 "Include_polarization",
                 "Obs_frequency")

class Emission_models():

    __slots__ = ("Emission_power_law",
                 "Source_f_power_law",
                 "Absorbtion_coeff",
                 "Emission_coeff",
                 "Kappa",
                 "Debug_j_I_value",
                 "Debug_j_Q_value",
                 "Debug_j_U_value",
                 "Debug_j_V_value",
                 "Debug_alpha_I_value",
                 "Debug_alpha_Q_value",
                 "Debug_alpha_U_value",
                 "Debug_alpha_V_value",
                 "Debug_rho_I_value",
                 "Debug_rho_Q_value",
                 "Debug_rho_U_value",
                 "Debug_rho_V_value",)  

class File_manager():

    __slots__ = ("Sim_mode_1_input_file_path", 
                 "Output_file_directory", 
                 "Common_file_names", 
                 "Vert_shader_path", 
                 "Frag_shader_path", 
                 "Truncate_files")

class Simulation_configurator:

    __slots__ = ("simulation_name", 
                 "geodesic_integrator", 
                 "emission_integrator", 
                 "metric_parameters", 
                 "disk_model", 
                 "hotspot_model", 
                 "observer", 
                 "emission_models", 
                 "NT_model_params", 
                 "file_manager", 
                 "average_emission_pitch_angle", 
                 "emission_pitch_angle_samples_to_average",
                 "object_mass",
                 "simulation_mode",
                 "sim_mode_1_param_value_number",
                 "sim_mode_2_X_init",
                 "sim_mode_2_Y_init",
                 "min_image_order",
                 "max_image_order",
                 "Order_counting_scheme")

    def __init__(self, 
                 Average_emission_pitch_angle: dict[str, int | str] = {"Value": 1, "Unit": "[-]"}, 
                 emission_pitch_angle_samples_to_average: dict[str, int | str] = {"Value": 50, "Units": "[-]"},
                 object_mass: dict[str, float | str] = {"Value": 6.2e9, "Unit": "[M_sun]"},
                 simulation_name: dict[str, str] = {"Value": "Test_Simulation", "Unit": "[-]"},
                 simulation_mode: dict[str, int | str] = {"Value": 0, "Unit": "[-]"}, 
                 sim_mode_1_param_value_number: dict[str, int | str] = {"Value": 1, "Unit": "[-]"},
                 sim_mode_2_X_init: dict[str, float | str] = {"Value": 1, "Unit": "[M]"},
                 sim_mode_2_Y_init: dict[str, float | str] = {"Value": 1, "Unit": "[M]"},
                 min_image_order: dict[str, int | str] = {"Value": 0, "Unit": "[-]"},
                 max_image_order: dict[str, int | str] = {"Value": 4, "Unit": "[-]"},
                 Order_counting_scheme: dict[str, str] = {"Value": "Turning point based", "Unit": "[-]"}):

        self.average_emission_pitch_angle = Average_emission_pitch_angle
        self.emission_pitch_angle_samples_to_average = emission_pitch_angle_samples_to_average
        self.simulation_name = simulation_name
        self.object_mass = object_mass
        self.simulation_mode = simulation_mode
        self.sim_mode_1_param_value_number = sim_mode_1_param_value_number
        self.sim_mode_2_X_init = sim_mode_2_X_init
        self.sim_mode_2_Y_init = sim_mode_2_Y_init
        self.min_image_order = min_image_order
        self.max_image_order = max_image_order
        self.Order_counting_scheme = Order_counting_scheme

        self._configure_geodesic_integrator_settings()
        self._configure_rad_transfer_integrator_settings()
        self._configure_observer()
        self._configure_disk_model()
        self._configure_hotspot_model()
        self._configure_file_manager()
        self._configure_metric_parameters()
        self._configure_emission_models()

    def _configure_geodesic_integrator_settings(self, Init_stepsize: dict[str, float | str] = {"Value": 1e-5, "Unit": "[M]"},
                                             RK_abs_accuracy: dict[str, float | str] = {"Value": 1e-13, "Unit": "[-]"},
                                             RK_rel_accuracy: dict[str, float | str] = {"Value": 1e-13, "Unit": "[-]"},
                                             ESDIRK54_abs_accuracy: dict[str, float | str] = {"Value": 1e-6, "Unit": "[-]"},
                                             ESDIRK54_rel_accuracy: dict[str, float | str] = {"Value": 1e-6, "Unit": "[-]"},
                                             Step_controller_type: dict[str, str] = {"Value": "Gustafsson", "Unit": "[-]"},
                                             Safety_factor_1: dict[str, float | str] = {"Value": 0.9, "Unit": "[-]"},
                                             Safety_factor_2: dict[str, float | str] = {"Value": 1e-35, "Unit": "[-]"},
                                             Max_rel_step_increase: dict[str, float | str] = {"Value": 2, "Unit": "[-]"},
                                             Min_rel_step_increase: dict[str, float | str] = {"Value": 0.01, "Unit": "[-]"},
                                             RK_Step_controller_I_gain: dict[str, float | str] = {"Value": 0.58 / 7, "Unit": "[-]"},
                                             RK_Step_controller_P_gain: dict[str, float | str] = {"Value": 0.21 / 7, "Unit": "[-]"},
                                             RK_Step_controller_D_gain: dict[str, float | str] = {"Value": 0.1 / 7, "Unit": "[-]"},
                                             RK_Gustafsson_controller_k_1: dict[str, float | str] = {"Value": 0.367 / 8, "Unit": "[-]"},
                                             RK_Gustafsson_controller_k_2: dict[str, float | str] = {"Value": 0.268 / 8, "Unit": "[-]"},
                                             ESDIRK54_Step_controller_I_gain: dict[str, float | str] = {"Value": 0.58 / 5, "Unit": "[-]"},
                                             ESDIRK54_Step_controller_P_gain: dict[str, float | str] = {"Value": 0.21 / 5, "Unit": "[-]"},
                                             ESDIRK54_Step_controller_D_gain: dict[str, float | str] = {"Value": 0.1 / 5, "Unit": "[-]"},
                                             ESDIRK54_Gustafsson_controller_k_1: dict[str, float | str] = {"Value": 0.367 / 5, "Unit": "[-]"},
                                             ESDIRK54_Gustafsson_controller_k_2: dict[str, float | str] = {"Value": 0.268 / 5, "Unit": "[-]"},
                                             Max_integration_count: dict[str, float | str] = {"Value": 1e6, "Unit": "[-]"},
                                             max_affine_parameter: dict[str, float | str] = {"Value": 1e6, "Unit": "[M]"},
                                             use_adaptive_step: dict[str, int | str] = {"Value": 1, "Unit": "[M]"},
                                             max_upper_stepsize: dict[str, float | str] = {"Value": 100, "Unit": "[M]"},
                                             min_upper_stepsize: dict[str, float | str] = {"Value": 95, "Unit": "[M]"},
                                             max_step_b_coeff: dict[str, float | str] = {"Value": 0.004, "Unit": "[-]"},
                                             dist_at_min_upper_stepsize: dict[str, float | str] = {"Value": 15, "Unit": "[M]"},
                                             Integrator_type: dict[str, str] = {"Value": "RK78_DP", "Unit": "[-]"},
                                             Max_step_in_emission_medium: dict[str, float | str] = {"Value": 100, "Unit": "[-]"},
                                             Propagate_optical_depth:  dict[str, int | str] = {"Value": 1, "Unit": "[-]"},):

        self.geodesic_integrator = Geodesic_Integrator()

        self.geodesic_integrator.init_stepsize = Init_stepsize
        self.geodesic_integrator.RK_abs_accuracy = RK_abs_accuracy
        self.geodesic_integrator.RK_rel_accuracy = RK_rel_accuracy
        self.geodesic_integrator.ESDIRK54_abs_accuracy = ESDIRK54_abs_accuracy
        self.geodesic_integrator.ESDIRK54_rel_accuracy = ESDIRK54_rel_accuracy
        self.geodesic_integrator.Step_controller_type = Step_controller_type
        self.geodesic_integrator.step_controller_safety_factor_1 = Safety_factor_1
        self.geodesic_integrator.step_controller_safety_factor_2 = Safety_factor_2
        self.geodesic_integrator.Max_rel_step_increase = Max_rel_step_increase
        self.geodesic_integrator.Min_rel_step_increase = Min_rel_step_increase
        self.geodesic_integrator.RK_PID_controller_I_gain = RK_Step_controller_I_gain
        self.geodesic_integrator.RK_PID_controller_P_gain = RK_Step_controller_P_gain
        self.geodesic_integrator.RK_PID_controller_D_gain = RK_Step_controller_D_gain
        self.geodesic_integrator.RK_Gustafsson_controller_k_1 = RK_Gustafsson_controller_k_1
        self.geodesic_integrator.RK_Gustafsson_controller_k_2 = RK_Gustafsson_controller_k_2
        
        self.geodesic_integrator.ESDIRK54_PID_controller_I_gain = ESDIRK54_Step_controller_I_gain
        self.geodesic_integrator.ESDIRK54_PID_controller_P_gain = ESDIRK54_Step_controller_P_gain
        self.geodesic_integrator.ESDIRK54_PID_controller_D_gain = ESDIRK54_Step_controller_D_gain
        self.geodesic_integrator.ESDIRK54_Gustafsson_controller_k_1 = ESDIRK54_Gustafsson_controller_k_1
        self.geodesic_integrator.ESDIRK54_Gustafsson_controller_k_2 = ESDIRK54_Gustafsson_controller_k_2
        
        self.geodesic_integrator.max_integration_count  = Max_integration_count
        self.geodesic_integrator.max_affine_parameter = max_affine_parameter
        self.geodesic_integrator.use_adaptive_step = use_adaptive_step
        self.geodesic_integrator.max_upper_stepsize = max_upper_stepsize
        self.geodesic_integrator.min_upper_stepsize = min_upper_stepsize
        self.geodesic_integrator.max_step_b_coeff = max_step_b_coeff
        self.geodesic_integrator.dist_at_min_upper_stepsize = dist_at_min_upper_stepsize
        self.geodesic_integrator.Integrator_type = Integrator_type
        self.geodesic_integrator.Max_step_in_emission_medium = Max_step_in_emission_medium
        self.geodesic_integrator.Propagate_optical_depth = Propagate_optical_depth
        
    def _configure_rad_transfer_integrator_settings(self,
                                                    Rad_Transfer_Integrator_type: dict[str, str] = {"Value": "RK78_Fehlberg", "Unit": "[-]"},
                                                    Parallel_Transport_Integrator_type: dict[str, str] = {"Value": "RK78_Fehlberg", "Unit": "[-]"}):

        self.emission_integrator = Emission_Integrator()
        self.emission_integrator.Rad_Transfer_Integrator_type = Rad_Transfer_Integrator_type
        self.emission_integrator.Parallel_Transport_Integrator_type = Parallel_Transport_Integrator_type

    def _configure_observer(self, Init_time:dict[str, float | str] = {"Value": 0, "Unit": "[M]"},
                                  Distance: dict[str, float | str] = {"Value": 1e4, "Unit": "[M]"},
                                  Inclination: dict[str, float | str] = {"Value": 160 / 180 * pi, "Unit": "[Rad]"},
                                  Azimuth: dict[str, float | str] = {"Value": 0.0, "Unit": "[Rad]"},
                                  Cam_rotation_angle: dict[str, float | str] = {"Value": 0.0, "Unit": "[Rad]"},
                                  Image_y_min: dict[str, float | str] = {"Value": -15, "Unit": "[M]"},
                                  Image_y_max: dict[str, float | str] = {"Value":  15, "Unit": "[M]"},
                                  Image_x_min: dict[str, float | str] = {"Value": -15, "Unit": "[M]"},
                                  Image_x_max: dict[str, float | str] = {"Value":  15, "Unit": "[M]"},
                                  Image_y_angle_min: dict[str, float | str] = {"Value": 0, "Unit": "[Rad]"},
                                  Image_y_angle_max: dict[str, float | str] = {"Value": 0, "Unit": "[Rad]"},
                                  Image_x_angle_min: dict[str, float | str] = {"Value": 0, "Unit": "[Rad]"},
                                  Image_x_angle_max: dict[str, float | str] = {"Value": 0, "Unit": "[Rad]"},
                                  Use_angular_coords: dict[str, int | str] = {"Value": 0, "Unit": "[-]"},
                                  Resolution_y: dict[str, int | str] = {"Value": 2048, "Unit": "[-]"},
                                  Resolution_x: dict[str, int | str] = {"Value": 2048, "Unit": "[-]"},
                                  Observation_frequency: dict[str, float | str] = {"Value": 230e9, "Unit": "[Hz]"},
                                  Include_polarization: dict[str, int | str] = {"Value": 0, "Unit": "[-]"}):
        
        self.observer = Observer()

        self.observer.Init_time = Init_time
        self.observer.Distance = Distance
        self.observer.Inclination = Inclination
        self.observer.Azimuth = Azimuth
        self.observer.Cam_rotation_angle = Cam_rotation_angle
        self.observer.Image_y_min  = Image_y_min
        self.observer.Image_y_max  = Image_y_max
        self.observer.Image_x_min  = Image_x_min
        self.observer.Image_x_max  = Image_x_max
        
        self.observer.Image_y_angle_min = Image_y_angle_min
        self.observer.Image_y_angle_max = Image_y_angle_max
        self.observer.Image_x_angle_min = Image_x_angle_min
        self.observer.Image_x_angle_max = Image_x_angle_max
        self.observer.Use_angular_coords = Use_angular_coords
        
        self.observer.Resolution_x = Resolution_x
        self.observer.Resolution_y = Resolution_y

        self.observer.Include_polarization = Include_polarization
        self.observer.Obs_frequency        = Observation_frequency

    def _configure_metric_parameters(self, Mass: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"}, 
                                           Spin: dict[str, float | str] = {"Value": 0.98, "Unit": "[M]"}, 
                                           Horizon_radius: dict[str, float | str] = {"Value": 2, "Unit": "[M]"}, 
                                           WH_redshift: dict[str, float | str] = {"Value": 2.0, "Unit": "[M]"},
                                           WH_r_throat: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"}, 
                                           WH_stop_at_throat: dict[str, float | str] = {"Value": 0, "Unit": "[-]"}, 
                                           RBH_param: dict[str, float | str] = {"Value": 0.5, "Unit": "[M]"}, 
                                           JNW_gamma: dict[str, float | str] = {"Value": 0.48, "Unit": "[-]"}, 
                                           EGB_gamma: dict[str, float | str] = {"Value": 1.15, "Unit": "[M^2]"}, 
                                           Halo_compactness: dict[str, float | str] = {"Value": 1e-4, "Unit": "[-]"},
                                           Halo_mass: dict[str, float | str] = {"Value": 1e4, "Unit": "[M]"},
                                           Metric_type: dict[str, str] = {"Value": "Kerr", "Unit": "[-]"},
                                           Numerical_metric_data_path: str = "",
                                           Numerical_stellar_surface_path: str = "",
                                           Numerical_metric_anzatz_type: dict[str, str] = {"Value": "Anzatz_1", "Unit": "[-]"},
                                           Numerical_metric_compactification_type: dict[str, str] = {"Value": "BH_Scheme", "Unit": "[-]"},
                                           Numerical_metric_spline_type: dict[str, str] = {"Value": "GSL_cubic", "Unit": "[-]"},
                                           Distance_to_singular_point: dict[str, float | str] = {"Value": 1e-4, "Unit": "[M]"},
                                           Scattering_radius: dict[str, float | str] = {"Value": 100, "Unit": "[M]"},):

        self.metric_parameters = Metric_parameters()

        self.metric_parameters.Mass = Mass
        self.metric_parameters.Spin = Spin
        self.metric_parameters.Horizon_radius = Horizon_radius
        self.metric_parameters.WH_redshift = WH_redshift
        self.metric_parameters.WH_r_throat = WH_r_throat
        self.metric_parameters.WH_stop_at_throat = WH_stop_at_throat
        self.metric_parameters.RBH_param = RBH_param
        self.metric_parameters.JNW_gamma = JNW_gamma
        self.metric_parameters.EGB_gamma = EGB_gamma
        self.metric_parameters.Halo_compactness = Halo_compactness
        self.metric_parameters.Halo_mass = Halo_mass
        self.metric_parameters.Metric_type = Metric_type
        self.metric_parameters.Numerical_metric_spline_type = Numerical_metric_spline_type
        self.metric_parameters.Numerical_metric_spline_path = Numerical_metric_data_path
        self.metric_parameters.Numerical_metric_compactification_type = Numerical_metric_compactification_type
        self.metric_parameters.Numerical_stellar_surface_path = Numerical_stellar_surface_path
        self.metric_parameters.Numerical_metric_anzatz_type = Numerical_metric_anzatz_type
        self.metric_parameters.Scattering_radius = Scattering_radius
        self.metric_parameters.Distance_to_singular_point = Distance_to_singular_point

    def _configure_emission_models(self, Emission_power_law: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Source_f_power_law: dict[str, float | str] = {"Value": 2.5, "Unit": "[-]"},
                                         Absorbtion_coeff: dict[str, float | str] = {"Value": 1e5, "Unit": "[?]"},
                                         Emission_coeff: dict[str, float | str] = {"Value": 3e-18, "Unit": "[erg / (cm^3 s sr Hz)]"},
                                         Kappa: dict[str, float | str] = {"Value": 4.0, "Unit": "[-]"},
                                         Debug_j_I_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_j_Q_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_j_U_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_j_V_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_alpha_I_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_alpha_Q_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_alpha_U_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_alpha_V_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_rho_I_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_rho_Q_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_rho_U_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"},
                                         Debug_rho_V_value: dict[str, float | str] = {"Value": 0.0, "Unit": "[-]"}):
        
        self.emission_models = Emission_models()

        self.emission_models.Emission_power_law = Emission_power_law
        self.emission_models.Source_f_power_law = Source_f_power_law
        self.emission_models.Absorbtion_coeff   = Absorbtion_coeff
        self.emission_models.Emission_coeff     = Emission_coeff
        self.emission_models.Kappa              = Kappa
        
        self.emission_models.Debug_j_I_value = Debug_j_I_value
        self.emission_models.Debug_j_Q_value = Debug_j_Q_value
        self.emission_models.Debug_j_U_value = Debug_j_U_value
        self.emission_models.Debug_j_V_value = Debug_j_V_value
        self.emission_models.Debug_alpha_I_value = Debug_alpha_I_value
        self.emission_models.Debug_alpha_Q_value = Debug_alpha_Q_value
        self.emission_models.Debug_alpha_U_value = Debug_alpha_U_value
        self.emission_models.Debug_alpha_V_value = Debug_alpha_V_value
        self.emission_models.Debug_rho_I_value = Debug_rho_I_value
        self.emission_models.Debug_rho_Q_value = Debug_rho_Q_value
        self.emission_models.Debug_rho_U_value = Debug_rho_U_value
        self.emission_models.Debug_rho_V_value = Debug_rho_V_value\
            
    def _configure_disk_model(self, Enabled_flag: dict[str, str | int] = {"Value": 1, "Unit": "[-]"},
                                    Max_density: dict[str, str | float] = {"Value": 1e5, "Unit": "[-]"},
                                    
                                    Ensamble_type: dict[str, str] = {"Value": "Thermal", "Unit": "[-]"},
                                    Disk_Model: dict[str, str] = {"Value": "Phenom_RIAF_1", "Unit": "[-]"},
                                    Velocity_profile: dict[str, str] = {"Value": "Theta Dependant", "Unit": "[-]"},
                                    Density_scale_factor: dict[str, float | str] = {"Value": 1e5, "Unit": "[g/cm^3]"},
                                    Temperature_scale_factor: dict[str, float | str] = {"Value": 1e11, "Unit": "[K]"},
                                    
                                    Opening_angle: dict[str, float | str] = {"Value": 0.1, "Unit": "[tan(angle)]"},
                                    Density_power_law_scale: dict[str, float | str] = {"Value": 5.0, "Unit": "[M]"},
                                    Density_power_law_power : dict[str, float | str] = {"Value": 2.0, "Unit": "[-]"},
                                    Temperature_power_law_scale: dict[str, float | str] = {"Value": 5.0, "Unit": "[M]"},
                                    Temperature_power_law_power: dict[str, float | str] = {"Value": 1.0, "Unit": "[-]"},    
                                    Density_cutoff_radius: dict[str, float | str] = {"Value": 5.0, "Unit": "[M]"},
                                    Density_cutoff_scale: dict[str, float | str] = {"Value": 0.4, "Unit": "[M]"},
                                    Temperature_cutoff_radius: dict[str, float | str] = {"Value": 5.0, "Unit": "[M]"},
                                    Temperature_cutoff_scale: dict[str, float | str] = {"Value": 0.4, "Unit": "[M]"},
                                    
                                    Radial_scale: dict[str, float | str] = {"Value": 0.3, "Unit": "[M]"},
                                    Vertical_scale: dict[str, float | str] = {"Value": 10.0, "Unit": "[M]"},
                                    
                                    Magnetization: dict[str, float | str] = {"Value": 0.01, "Unit": "[-]"},
                                    Mag_field_geometry_r: dict[str, float | str] = {"Value": 0.5, "Unit": "[-]"},
                                    Mag_field_geometry_theta: dict[str, float | str] = {"Value": 0, "Unit": "[-]"},
                                    Mag_field_geometry_phi: dict[str, float | str] = {"Value": 0.87, "Unit": "[-]"},
                                    
                                    Mag_field_magnitude_scale: dict[str, float | str] = {"Value": 100, "Unit": "[G]"},
                                    Mag_field_power: dict[str, float | str] = {"Value": 1, "Unit": "[-]"},
                                    Mag_field_radial_scale: dict[str, float | str] = {"Value": 5, "Unit": "[M]"},
                                    Mag_field_geometry: dict[str, str] = {"Value": "Constant", "Unit": "[-]"},
                                    Mag_field_magnitude_profile: dict[str, str] = {"Value": "Magnetization_based", "Unit": "[-]"},
                                    
                                    Threshold_relative_density: dict[str, float | str] = {"Value": 1e-3, "Unit": "[-]"},
                                    
                                    r_in_NT_disk: dict[str, float | str] = {"Value": 6, "Unit": "[M]"},
                                    r_out_NT_disk: dict[str, float | str] = {"Value": 25, "Unit": "[M]"}, 
                                    
                                    r_ISCO: dict[str, float | str] = {"Value": 6, "Unit": "[M]"}, 
                                    Ang_momentum_below_ISCO: dict[str, float | str] = {"Value": 1, "Unit": "[M]"},
                                    Ang_momentum_exponent: dict[str, float | str] = {"Value": 1, "Unit": "[M]"},
                                    
                                    Numerical_XML_path: str = "",
                                    Numerical_spline_type: dict[str, str] = {"Value": "GSL_cubic", "Unit": "[-]"},):
        
        self.disk_model = Disk_model()
        
        self.disk_model.r_ISCO = r_ISCO
        self.disk_model.Ang_momentum_below_ISCO = Ang_momentum_below_ISCO
        self.disk_model.Ang_momentum_exponent = Ang_momentum_exponent
        
        self.disk_model.Max_density = Max_density
        self.disk_model.Enabled_flag = Enabled_flag
        
        self.disk_model.Ensamble_type = Ensamble_type
        self.disk_model.Disk_Model  = Disk_Model
        self.disk_model.Velocity_profile = Velocity_profile
        self.disk_model.Threshold_relative_density = Threshold_relative_density 
        
        
        self.disk_model.NT_disk_params = NT_disk_params_class()
        self.disk_model.NT_disk_params.r_in = r_in_NT_disk
        self.disk_model.NT_disk_params.r_out = r_out_NT_disk
        self.disk_model.NT_disk_params.Mag_field_geometry_r     = Mag_field_geometry_r
        self.disk_model.NT_disk_params.Mag_field_geometry_theta = Mag_field_geometry_theta
        self.disk_model.NT_disk_params.Mag_field_geometry_phi   = Mag_field_geometry_phi
        
        self.disk_model.Numerical_disk_params = Numerical_disk_params_class()
        self.disk_model.Numerical_disk_params.Numerical_XML_path = Numerical_XML_path
        self.disk_model.Numerical_disk_params.Spline_type = Numerical_spline_type
        
        self.disk_model.Colab_test_1_disk_params = Colab_test_1_disk_params_class()
        self.disk_model.Colab_test_1_disk_params.Vertical_scale = Vertical_scale
        self.disk_model.Colab_test_1_disk_params.Radial_scale = Radial_scale
                
        self.disk_model.Colab_test_1_disk_params.Density_scale_factor     = Density_scale_factor
        self.disk_model.Colab_test_1_disk_params.Mag_field_magnitude_profile  = Mag_field_magnitude_profile
        
        self.disk_model.Colab_test_1_disk_params.Magnetization = Magnetization
        self.disk_model.Colab_test_1_disk_params.Mag_field_magnitude_scale = Mag_field_magnitude_scale
        self.disk_model.Colab_test_1_disk_params.Mag_field_power        = Mag_field_power
        self.disk_model.Colab_test_1_disk_params.Mag_field_radial_scale = Mag_field_radial_scale
        
        self.disk_model.Colab_test_1_disk_params.Mag_field_geometry_r     = Mag_field_geometry_r
        self.disk_model.Colab_test_1_disk_params.Mag_field_geometry_theta = Mag_field_geometry_theta
        self.disk_model.Colab_test_1_disk_params.Mag_field_geometry_phi   = Mag_field_geometry_phi
        self.disk_model.Colab_test_1_disk_params.Mag_field_geometry = Mag_field_geometry
        
                
        self.disk_model.Common_RIAF_disk_params = Common_RIAF_disk_params_class()   
        self.disk_model.Common_RIAF_disk_params.Density_scale_factor     = Density_scale_factor
        self.disk_model.Common_RIAF_disk_params.Temperature_scale_factor = Temperature_scale_factor

        self.disk_model.Common_RIAF_disk_params.Mag_field_geometry_r     = Mag_field_geometry_r
        self.disk_model.Common_RIAF_disk_params.Mag_field_geometry_theta = Mag_field_geometry_theta
        self.disk_model.Common_RIAF_disk_params.Mag_field_geometry_phi   = Mag_field_geometry_phi
        self.disk_model.Common_RIAF_disk_params.Magnetization            = Magnetization
            
        self.disk_model.Common_RIAF_disk_params.Opening_angle = Opening_angle
        self.disk_model.Common_RIAF_disk_params.Density_power_law_scale = Density_power_law_scale
        self.disk_model.Common_RIAF_disk_params.Density_power_law_power = Density_power_law_power
        self.disk_model.Common_RIAF_disk_params.Temperature_power_law_scale = Temperature_power_law_scale
        self.disk_model.Common_RIAF_disk_params.Temperature_power_law_power = Temperature_power_law_power
        self.disk_model.Common_RIAF_disk_params.Density_cutoff_radius     = Density_cutoff_radius
        self.disk_model.Common_RIAF_disk_params.Density_cutoff_scale      = Density_cutoff_scale
        self.disk_model.Common_RIAF_disk_params.Temperature_cutoff_radius = Temperature_cutoff_radius
        self.disk_model.Common_RIAF_disk_params.Temperature_cutoff_scale  = Temperature_cutoff_scale
            
        self.disk_model.Common_RIAF_disk_params.Mag_field_magnitude_scale = Mag_field_magnitude_scale
        self.disk_model.Common_RIAF_disk_params.Mag_field_power        = Mag_field_power
        self.disk_model.Common_RIAF_disk_params.Mag_field_radial_scale = Mag_field_radial_scale
        self.disk_model.Common_RIAF_disk_params.Mag_field_geometry     = Mag_field_geometry
        self.disk_model.Common_RIAF_disk_params.Mag_field_magnitude_profile  = Mag_field_magnitude_profile
        
    def _configure_hotspot_model(self, Enabled_flag: dict[str, str | int] = {"Value": 1, "Unit": "[-]"},
                                       Ensamble_type: dict[str, str] = {"Value": "Kappa", "Unit": "[-]"},
                                       Density_profile: dict[str, str] = {"Value": "Gaussian", "Unit": "[-]"},
                                       Temperature_profile: dict[str, str] = {"Value": "Gaussian", "Unit": "[-]"},
                                       Velocity_profile: dict[str, str] = {"Value": "Circular Fixed Rate", "Unit": "[-]"},
                                       
                                       Radius: dict[str, float | str] = {"Value": 1, "Unit": "[M]"},
                                       Temporal_spread: dict[str, float | str] = {"Value": 85, "Unit": "[GM/c^3]"},
                                       Density_spread: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"},
                                       Density_power_law_power: dict[str, float | str] = {"Value": 0.0, "Unit": "[M]"}, 
                                       Density_power_law_scale: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"}, 
                                       Temperature_spread: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"},
                                       Temperature_power_law_power: dict[str, float | str] = {"Value": 0.0, "Unit": "[M]"}, 
                                       Temperature_power_law_scale: dict[str, float | str] = {"Value": 1.0, "Unit": "[M]"}, 
                                       
                                       Density_scale_factor: dict[str, float | str] = {"Value": 1e6, "Unit": "[g/cm^3]"},
                                       Temperature_scale_factor: dict[str, float | str] = {"Value": 1e11, "Unit": "[K]"},
                                       
                                       Mag_field_magnitude_profile: dict[str, str] = {"Value": "Magnetization_based", "Unit": "[-]"},
                                       Mag_field_geometry_r: dict[str, float | str] = {"Value": 0.5, "Unit": "[-]"},
                                       Mag_field_geometry_theta: dict[str, float | str] = {"Value": 0, "Unit": "[-]"},
                                       Mag_field_geometry_phi: dict[str, float | str] = {"Value": 0.87, "Unit": "[-]"},
                                       Mag_field_magnitude_scale: dict[str, float | str] = {"Value": 100, "Unit": "[G]"},
                                       Mag_field_power: dict[str, float | str] = {"Value": 1, "Unit": "[-]"},
                                       Mag_field_radial_scale: dict[str, float | str] = {"Value": 5, "Unit": "[M]"},
                                       Mag_field_geometry: dict[str, str] = {"Value": "Constant", "Unit": "[-]"},
                                       Magnetization: dict[str, float | str] = {"Value": 1.0,  "Unit": "[-]"},
                                       
                                       Coord_time_at_max: dict[str, float | str] = {"Value": 0, "Unit": "[GM/c^3]"},
                                       Distance: dict[str, float | str] = {"Value": 8.0, "Unit": "[M]"},
                                       Inclination: dict[str, float | str] = {"Value": pi / 2,  "Unit": "[Rad]"},
                                       Azimuth: dict[str, float | str] = {"Value": 0,  "Unit": "[Rad]"},
                                       Threshold_relative_density: dict[str, float | str] = {"Value": 1e-3,  "Unit": "[-]"}):

        self.hotspot_model = Hotspot_model()
        self.hotspot_model.Enabled_flag = Enabled_flag

        self.hotspot_model.Ensamble_type       = Ensamble_type     
        self.hotspot_model.Density_profile     = Density_profile   
        self.hotspot_model.Temperature_profile = Temperature_profile
        
        self.hotspot_model.Velocity_profile         = Velocity_profile

        self.hotspot_model.Density_scale_factor     = Density_scale_factor     
        self.hotspot_model.Density_power_law_power  = Density_power_law_power
        self.hotspot_model.Density_power_law_scale  = Density_power_law_scale
        self.hotspot_model.Temperature_scale_factor = Temperature_scale_factor  
        self.hotspot_model.Temperature_power_law_power  = Temperature_power_law_power
        self.hotspot_model.Temperature_power_law_scale  = Temperature_power_law_scale

        self.hotspot_model.Mag_field_magnitude_profile = Mag_field_magnitude_profile
        self.hotspot_model.Mag_field_geometry_r = Mag_field_geometry_r
        self.hotspot_model.Mag_field_geometry_theta = Mag_field_geometry_theta
        self.hotspot_model.Mag_field_geometry_phi = Mag_field_geometry_phi
        self.hotspot_model.Mag_field_magnitude_scale = Mag_field_magnitude_scale
        self.hotspot_model.Mag_field_power = Mag_field_power
        self.hotspot_model.Mag_field_radial_scale = Mag_field_radial_scale
        self.hotspot_model.Mag_field_geometry = Mag_field_geometry

        self.hotspot_model.Density_spread     = Density_spread  
        self.hotspot_model.Temperature_spread = Temperature_spread
        self.hotspot_model.Radius             = Radius          
        self.hotspot_model.Temporal_spread    = Temporal_spread
        self.hotspot_model.Coord_time_at_max  = Coord_time_at_max
        self.hotspot_model.Distance           = Distance          
        self.hotspot_model.Inclination        = Inclination       
        self.hotspot_model.Azimuth            = Azimuth           
        self.hotspot_model.Magnetization      = Magnetization     
        
        self.hotspot_model.Threshold_relative_density = Threshold_relative_density         

    def _configure_file_manager(self, Vert_shader_path: str = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Libraries/shaders/default.vert",
                                      Frag_shader_path: str = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Libraries/shaders/default.frag",
                                      Output_file_directory: str = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Sim_Results",
                                      Common_file_names: str = "",
                                      Sim_mode_1_input_file_path: str = "",
                                      Truncate_files: int = 1):                       

        self.file_manager = File_manager()

        self.file_manager.Vert_shader_path = Vert_shader_path
        self.file_manager.Frag_shader_path = Frag_shader_path
        self.file_manager.Output_file_directory = Output_file_directory
        self.file_manager.Common_file_names = Common_file_names
        self.file_manager.Sim_mode_1_input_file_path = Sim_mode_1_input_file_path
        self.file_manager.Truncate_files = Truncate_files

    def generate_simulation_input(self, Path_to_input_dir: str, Input_file_name: str):

        Encoding = 'UTF-8'
        XML_root_node = ET.Element("Simulation_Input", {"Simulation_Name": self.simulation_name["Value"]})
        ET.SubElement(XML_root_node, "Simulation_mode", units = str(self.simulation_mode["Unit"])).text = "{}".format(self.simulation_mode["Value"])
        ET.SubElement(XML_root_node, "Average_emission_pitch_angle", units = "[-]").text = "{}".format(self.average_emission_pitch_angle["Value"])
        ET.SubElement(XML_root_node, "Emission_pitch_angle_samples_to_average", units = "[-]").text = "{}".format(self.emission_pitch_angle_samples_to_average["Value"])
        ET.SubElement(XML_root_node, "Central_object_mass", units = str(self.object_mass["Unit"])).text = "{}".format(self.object_mass["Value"])
        ET.SubElement(XML_root_node, "Sim_mode_1_param_value_number", units = str(self.sim_mode_1_param_value_number["Unit"])).text = "{}".format(self.sim_mode_1_param_value_number["Value"])
        ET.SubElement(XML_root_node, "Sim_mode_2_X_init", units = str(self.sim_mode_2_X_init["Unit"])).text = "{}".format(self.sim_mode_2_X_init["Value"])
        ET.SubElement(XML_root_node, "Sim_mode_2_Y_init", units = str(self.sim_mode_2_Y_init["Unit"])).text = "{}".format(self.sim_mode_2_Y_init["Value"])
        ET.SubElement(XML_root_node, "Min_image_order", units = str(self.min_image_order["Unit"])).text = "{}".format(self.min_image_order["Value"])
        ET.SubElement(XML_root_node, "Max_image_order", units = str(self.max_image_order["Unit"])).text = "{}".format(self.max_image_order["Value"])
        ET.SubElement(XML_root_node, "Order_counting_scheme", units = str(self.Order_counting_scheme["Unit"])).text = "{}".format(self.Order_counting_scheme["Value"])
        
        # ============ Generate the metric XML section ============ #

        Metric_subelement = ET.SubElement(XML_root_node, "Metric")

        match self.metric_parameters.Metric_type["Value"]:
            
            case "Wormhole":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Wormhole")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "Spin_parameter", units = "[M]").text = "{}".format(self.metric_parameters.Spin["Value"])
                ET.SubElement(Metric_subelement, "WH_redshift", units = "[-]").text = "{}".format(self.metric_parameters.WH_redshift["Value"])
                ET.SubElement(Metric_subelement, "WH_r_throat", units = "[M]").text = "{}".format(self.metric_parameters.WH_r_throat["Value"])
                ET.SubElement(Metric_subelement, "WH_stop_at_throat", units = "[-]").text = "{}".format(self.metric_parameters.WH_stop_at_throat["Value"])

            case "Minkowski":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Minkowski")

            case "Janis-Newman-Winicour":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Janis-Newman-Winicour")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "JNW_gamma", units = "[-]").text = "{}".format(self.metric_parameters.JNW_gamma["Value"])

            case "Einstein-Gauss-Bonnet":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Einstein-Gauss-Bonnet")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "EGB_gamma", units = "[-]").text = "{}".format(self.metric_parameters.EGB_gamma["Value"])

            case "Regular-Black-Hole":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Regular-Black-Hole")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "RBH_param", units = "[-]").text = "{}".format(self.metric_parameters.RBH_param["Value"])

            case "Black-Hole-w-Dark-Matter":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Black-Hole-w-Dark-Matter")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "Halo_compactness", units = "[-]").text = "{}".format(self.metric_parameters.Halo_compactness["Value"])    
                ET.SubElement(Metric_subelement, "Halo_mass", units = "[M]").text = "{}".format(self.metric_parameters.Halo_mass["Value"]) 
                
            case "Numerical":
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Numerical")
                ET.SubElement(Metric_subelement, "Horizon_radius", units = "[G/c^2]").text = "{}".format(self.metric_parameters.Horizon_radius["Value"])
                ET.SubElement(Metric_subelement, "Numerical_metric_anzatz_type").text = "{}".format(self.metric_parameters.Numerical_metric_anzatz_type["Value"])
                ET.SubElement(Metric_subelement, "Numerical_metric_spline_path").text = "{}".format(self.metric_parameters.Numerical_metric_spline_path)
                ET.SubElement(Metric_subelement, "Numerical_stellar_surface_path").text = "{}".format(self.metric_parameters.Numerical_stellar_surface_path)
                ET.SubElement(Metric_subelement, "Numerical_metric_compactification_type").text = "{}".format(self.metric_parameters.Numerical_metric_compactification_type["Value"])
                
                ET.SubElement(Metric_subelement, "Numerical_metric_spline_type").text = "{}".format(self.metric_parameters.Numerical_metric_spline_type["Value"])
                
            case _:
                ET.SubElement(Metric_subelement, "Metric_type", units = "[-]").text = "{}".format("Kerr")
                ET.SubElement(Metric_subelement, "Mass", units = "[M]").text = "{}".format(self.metric_parameters.Mass["Value"])
                ET.SubElement(Metric_subelement, "Spin_parameter", units = "[M]").text = "{}".format(self.metric_parameters.Spin["Value"])
                
        ET.SubElement(Metric_subelement, "Scattering_radius", units = "[M]").text = "{}".format(self.metric_parameters.Scattering_radius["Value"])
        ET.SubElement(Metric_subelement, "Distance_to_singular_point", units = "[M]").text = "{}".format(self.metric_parameters.Distance_to_singular_point["Value"])
                

        # ============ Generate the observer XML section ============ #

        Observer_subelement = ET.SubElement(XML_root_node, "Observer")
        for Obs_attrib_name in self.observer.__slots__:
            Obs_attrib: dict[str, str | int | float] = getattr(self.observer, Obs_attrib_name)
            ET.SubElement(Observer_subelement, Obs_attrib_name, units = str(Obs_attrib["Unit"])).text = "{}".format(Obs_attrib["Value"])

        # ============ Generate the accretion disk XML section ============ #
        
        if self.disk_model.Disk_Model["Value"] != "Novikov-Thorne": 
        
            Common_slots = ["Max_density",
                            "Ensamble_type",
                            "Disk_Model",
                            "Velocity_profile",
                            "Threshold_relative_density",
                            "r_ISCO",
                            "Ang_momentum_below_ISCO",
                            "Ang_momentum_exponent"]
            
        else:
            Common_slots = ["Disk_Model"]

        Disk_subelement = ET.SubElement(XML_root_node, "Accretion_Disk", attrib = {"Enabled_Flag": "{}".format(self.disk_model.Enabled_flag["Value"])}) 

        if self.disk_model.Enabled_flag["Value"] == 1:

            Common_subelement = ET.SubElement(Disk_subelement, "Common_parameters") 
            for Disk_attrib_name in Common_slots:
                Disk_attrib: dict[str, str | int | float] = getattr(self.disk_model, Disk_attrib_name)
                Sub_element = ET.SubElement(Common_subelement, Disk_attrib_name, units = str(Disk_attrib["Unit"]))
                    
                if Disk_attrib_name == "Velocity_profile":
                    ET.SubElement(Sub_element, "Type", units = "-").text = "{}".format(Disk_attrib["Value"])
                else:
                    Sub_element.text = "{}".format(Disk_attrib["Value"])

            match self.disk_model.Disk_Model["Value"]:
            
                case "Novikov-Thorne":    
                    NT_disk_subelement = ET.SubElement(Disk_subelement, "Novikov_Thorne_profile") 
                    for Disk_attrib_name in self.disk_model.NT_disk_params.__slots__:
                        Disk_attrib: dict[str, str | int | float] = getattr(self.disk_model.NT_disk_params, Disk_attrib_name)
                        ET.SubElement(NT_disk_subelement, Disk_attrib_name, units = str(Disk_attrib["Unit"])).text = "{}".format(Disk_attrib["Value"])
                    
                case "Colab_test_1":
                    
                    # ------------- Colab test 1 profile subsection
                    Colab_test_1_subelement = ET.SubElement(Disk_subelement, "Colab_test_1_profile") 
                    for Disk_attrib_name in self.disk_model.Colab_test_1_disk_params.__slots__:
                        Disk_attrib: dict[str, str | int | float] = getattr(self.disk_model.Colab_test_1_disk_params, Disk_attrib_name)
                        ET.SubElement(Colab_test_1_subelement, Disk_attrib_name, units = str(Disk_attrib["Unit"])).text = "{}".format(Disk_attrib["Value"])
                        
                case "Numerical":
                    
                    # ------------- Numerical disk subsection
                    Numerical_disk_subelement = ET.SubElement(Disk_subelement, "Numerical_disk_profile") 
                    for Disk_attrib_name in self.disk_model.Numerical_disk_params.__slots__:
                        Disk_attrib: dict[str, str | int | float] = getattr(self.disk_model.Numerical_disk_params, Disk_attrib_name)
                        
                        if (Disk_attrib_name == "Numerical_XML_path"):
                            ET.SubElement(Numerical_disk_subelement, Disk_attrib_name).text = "{}".format(Disk_attrib)
                        else:
                            ET.SubElement(Numerical_disk_subelement, Disk_attrib_name, units = str(Disk_attrib["Unit"])).text = "{}".format(Disk_attrib["Value"])
                        
                case _:
                    
                    # ------------- Common RIAF disk subsection
                    Common_RIAF_subelement = ET.SubElement(Disk_subelement, "Common_RAIF_profile") 
                    for Disk_attrib_name in self.disk_model.Common_RIAF_disk_params.__slots__:
                        Disk_attrib: dict[str, str | int | float] = getattr(self.disk_model.Common_RIAF_disk_params, Disk_attrib_name)
                        ET.SubElement(Common_RIAF_subelement, Disk_attrib_name, units = str(Disk_attrib["Unit"])).text = "{}".format(Disk_attrib["Value"])
                    
        # ============ Generate the hotspot XML section ============ #

        Gaussian_density_slots = ["Density_spread"]
        Gaussian_temperature_slots = ["Temperature_spread"]
        
        Hybrid_density_slots = ["Density_spread", "Density_power_law_power", "Density_power_law_scale"]
        Hybrid_temperature_slots = ["Temperature_spread", "Temperature_power_law_power", "Temperature_power_law_scale"]
        
        Sphere_slots = ["Radius"]

        Common_slots = [slot for slot in self.hotspot_model.__slots__ if slot not in Gaussian_density_slots + 
                                                                                     Gaussian_temperature_slots + 
                                                                                     Sphere_slots + 
                                                                                     Hybrid_density_slots +
                                                                                     Hybrid_temperature_slots + 
                                                                                   ["Radial_velocity_fraction", "Enabled_flag"]]
        
        Hotspot_subelement = ET.SubElement(XML_root_node, "Hotspot", attrib = {"Enabled_Flag": "{}".format(self.hotspot_model.Enabled_flag["Value"])}) 
        
        if self.hotspot_model.Enabled_flag["Value"] == 1:
            
            for Hotspot_attrib_name in Common_slots:
                Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                Sub_element = ET.SubElement(Hotspot_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"]))
    
                if Hotspot_attrib_name == "Velocity_profile":
                    ET.SubElement(Sub_element, "Type", units = "-").text = "{}".format(Hotspot_attrib["Value"])
                else:
                    Sub_element.text = "{}".format(Hotspot_attrib["Value"])

            match self.hotspot_model.Density_profile["Value"]:

                case "Gaussian":
                    # ------------- Gaussian profile subsection
                    Gaussian_subelement = ET.SubElement(Hotspot_subelement, "Gaussian_profile") 
                    for Hotspot_attrib_name in Gaussian_density_slots:
                        Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                        ET.SubElement(Gaussian_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"])

                case "Hybrid_power_law_gaussian":
                    # ------------- Hybrid profile subsection
                    Hybrid_subelement = ET.SubElement(Hotspot_subelement, "Hybrid_power_law_gaussian_profile") 
                    for Hotspot_attrib_name in Hybrid_density_slots:
                        Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                        ET.SubElement(Hybrid_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"])
                
                case _:
                    # ------------- Spherical profile subsection
                    Spherical_subelement = ET.SubElement(Hotspot_subelement, "Spherical_profile") 
                    for Hotspot_attrib_name in Sphere_slots:
                        Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                        ET.SubElement(Spherical_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"])

            match self.hotspot_model.Temperature_profile["Value"]:

                case "Gaussian":
                    # ------------- Gaussian profile subsection
                    if "Gaussian_subelement" not in locals():
                        Gaussian_subelement = ET.SubElement(Hotspot_subelement, "Gaussian_profile") 
                    
                    for Hotspot_attrib_name in Gaussian_temperature_slots:
                        Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                        ET.SubElement(Gaussian_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"]) # type: ignore

                case "Hybrid_power_law_gaussian":
                    
                    if "Hybrid_subelement" not in locals():
                        Hybrid_subelement = ET.SubElement(Hotspot_subelement, "Hybrid_power_law_gaussian_profile") 

                    # ------------- Hybrid profile subsection
                    for Hotspot_attrib_name in Hybrid_temperature_slots:
                        Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                        ET.SubElement(Hybrid_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"]) # type: ignore

                case _:
                
                    # ------------- Spherical profile subsectiontry: 
                    if "Spherical_subelement" not in locals():
                        
                        Spherical_subelement = ET.SubElement(Hotspot_subelement, "Spherical_profile") 
                        
                        for Hotspot_attrib_name in Sphere_slots:
                            Hotspot_attrib: dict[str, str | int | float] = getattr(self.hotspot_model, Hotspot_attrib_name)
                            ET.SubElement(Spherical_subelement, Hotspot_attrib_name, units = str(Hotspot_attrib["Unit"])).text = "{}".format(Hotspot_attrib["Value"])

        # ============ Generate the emission models XML section ============ #

        Emission_subelement = ET.SubElement(XML_root_node, "Emission_models")

        if ((self.hotspot_model.Ensamble_type["Value"] == "Phenomenological" and self.hotspot_model.Enabled_flag["Value"] == 1) 
            or (self.disk_model.Ensamble_type["Value"] == "Phenomenological" and self.disk_model.Enabled_flag["Value"] == 1)):

            for Emission_attrib_name in self.emission_models.__slots__:

                attrib_mask = ['Emission_power_law', 'Source_f_power_law', 'Absorbtion_coeff', 'Emission_coeff']

                if Emission_attrib_name in attrib_mask:
                    Emission_attrib: dict[str, str | int | float] = getattr(self.emission_models, Emission_attrib_name)
                    ET.SubElement(Emission_subelement, Emission_attrib_name, units = str(Emission_attrib["Unit"])).text = "{}".format(Emission_attrib["Value"])

        if ((self.hotspot_model.Ensamble_type["Value"] == "Kappa" and self.hotspot_model.Enabled_flag["Value"] == 1) 
            or (self.disk_model.Ensamble_type["Value"] == "Kappa" and self.disk_model.Enabled_flag["Value"] == 1)):
            
            ET.SubElement(Emission_subelement, "Kappa", units = "[-]").text = "{}".format(getattr(self.emission_models, "Kappa")["Value"])

        if (self.disk_model.Ensamble_type["Value"] == "Debug_constant_functions"):
            
            attrib_mask = ['Emission_power_law', 'Source_f_power_law', 'Absorbtion_coeff', 'Emission_coeff', 'Kappa']
            
            for Emission_attrib_name in self.emission_models.__slots__:

                if Emission_attrib_name not in attrib_mask:
                    Emission_attrib: dict[str, str | int | float] = getattr(self.emission_models, Emission_attrib_name)
                    ET.SubElement(Emission_subelement, Emission_attrib_name, units = str(Emission_attrib["Unit"])).text = "{}".format(Emission_attrib["Value"])


        # ============ Generate the geodesic integrator XML section ============ #

        Integrator_subelement = ET.SubElement(XML_root_node, "Geodesic_Integrator")
        for Integrator_attrib_name in self.geodesic_integrator.__slots__:
            Integrator_attrib: dict[str, str | int | float] = getattr(self.geodesic_integrator, Integrator_attrib_name)
            ET.SubElement(Integrator_subelement, Integrator_attrib_name, units = str(Integrator_attrib["Unit"])).text = "{}".format(Integrator_attrib["Value"])
            
        # ============ Generate the radiative transfer integrator XML section ============ #

        Integrator_subelement = ET.SubElement(XML_root_node, "Emission_Integrator")
        for Integrator_attrib_name in self.emission_integrator.__slots__:
            Integrator_attrib: dict[str, str | int | float] = getattr(self.emission_integrator, Integrator_attrib_name)
            ET.SubElement(Integrator_subelement, Integrator_attrib_name, units = str(Integrator_attrib["Unit"])).text = "{}".format(Integrator_attrib["Value"])

        # ============ Generate the file paths XML section ============ #

        Files_subelement = ET.SubElement(XML_root_node, "File_Manager")
        for Files_attrib_name in self.file_manager.__slots__:
            Files_attrib: dict[str, str | int | float] = getattr(self.file_manager, Files_attrib_name)
            ET.SubElement(Files_subelement, Files_attrib_name).text = "{}".format(Files_attrib)

        # ========================================================== #

        XML_struct = xml.dom.minidom.parseString(ET.tostring(XML_root_node))
        formatted_XML_string = XML_struct.toprettyxml()
        Header, Body = formatted_XML_string.split('?>')

        if not os.path.exists(Path_to_input_dir):
            os.makedirs(Path_to_input_dir)

        with open(Path_to_input_dir + "\\" + Input_file_name, 'w') as xfile:
            xfile.write(Header + 'encoding=\"{}\"?>\n'.format(Encoding) + Body)
            xfile.close()
