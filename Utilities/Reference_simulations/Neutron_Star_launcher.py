import sys
import os
import shutil
import threading

""" Add the parent directory of this file to the search path, 
    so this script can be ran from the "Utilities" folder """
    
parent_directory = os.path.abspath('...')
sys.path.append(parent_directory)

from Mjolnir_Configurator import Simulation_configurator
from Support_functions.Parsers import Simulation_Parser
from Support_functions.Spacetimes_new import Kerr
from numpy import pi, array, append, float64, arctan, linspace
from numpy.typing import NDArray

from time import sleep

import matplotlib.pyplot as plt
import subprocess
import multiprocessing

class Simulation:
    
    def __init__(self, Inclination: float, B_field_r: float, B_field_theta: float, B_field_phi: float, Resolution: int, min_order: int, max_order: int) -> None:
        
        self.ADM_Mass = 1
        self.ADM_Ang_Momentum = 0

        self.r_ISCO = 2.5102209294e-01 
        
        self.Nominal_Resolution_x = Resolution
        self.Nominal_Resolution_y = Resolution
        
        self.max_order = max_order
        self.min_order = min_order
        
        self.B_field_r = B_field_r
        self.B_field_theta = B_field_theta
        self.B_field_phi = B_field_phi
        
        self.Segment_number = 4
    
        self.Inclination = Inclination
        
        self.Output_folder = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Utilities/Numerical_metric_runs/Neutron_Stars/Config_I_{}_deg_B_{}_{}_{}_min_order_{}_max_more_order_{}/".format(Inclination, B_field_r, B_field_theta, B_field_phi, min_order, max_order)

        # self.__setup_Kerr_analog()
        self.__setup_numerical_metric()

    def __setup_Kerr_analog(self):
        
        self.Sim_config_Kerr = Simulation_configurator()
        self.Kerr_metric_instance = Kerr(self.ADM_Mass, self.ADM_Ang_Momentum)
        
        self.Sim_config_Kerr.simulation_mode = {"Value": 0, "Unit": "[-]"}

        self.Sim_config_Kerr.min_image_order =  {"Value": self.min_order, "Unit": "[-]"}
        self.Sim_config_Kerr.max_image_order =  {"Value": self.max_order, "Unit": "[-]"}
        
        self.Sim_config_Kerr.Order_counting_scheme = {"Value": "Equatorial crossing based", "Unit": "[-]"}
        
        """ ================================================== The Metric ================================================== """
        
        self.Sim_config_Kerr.metric_parameters.Metric_type = {"Value": "Kerr", "Unit": "[-]"}
        
        self.Sim_config_Kerr.metric_parameters.Mass = {"Value": self.ADM_Mass, "Unit": "[M]"}
        self.Sim_config_Kerr.metric_parameters.Spin = {"Value": self.ADM_Ang_Momentum, "Unit": "[M]"}
        
        self.Sim_config_Kerr.metric_parameters.Scattering_radius = {"Value": 300 * self.ADM_Mass, "Unit": "[M]"} 
        
        self.Sim_config_Kerr.metric_parameters.Distance_to_singular_point = {"Value": 1e-3, "Unit": "[M]"}
        
        """ ================================================ Observer ================================================ """
   
        self.Sim_config_Kerr.observer.Distance    = {"Value": 1e4 * self.ADM_Mass, "Unit": "[M]"}
        self.Sim_config_Kerr.observer.Inclination = {"Value": self.Inclination * pi / 180, "Unit": "[Rad]"}
        
        self.Sim_config_Kerr.observer.Cam_rotation_angle = {"Value": 0, "Unit": "[Hz]"}
        self.Sim_config_Kerr.observer.Use_angular_coords = {"Value": 1, "Unit": "[M]"}
        
        self.Nominal_Image_x_max = 25 * self.ADM_Mass
        self.Nominal_Image_y_max = 25 * self.ADM_Mass
        
        self.Nominal_Image_x_min = -25 * self.ADM_Mass
        self.Nominal_Image_y_min = -25 * self.ADM_Mass
        
        self.Sim_config_Kerr.observer.Image_x_angle_max = {"Value":  arctan(self.Nominal_Image_x_max / self.Sim_config_Kerr.observer.Distance["Value"]), "Unit": "[Rad]"}
        self.Sim_config_Kerr.observer.Image_x_angle_min = {"Value":  arctan(self.Nominal_Image_x_min / self.Sim_config_Kerr.observer.Distance["Value"]), "Unit": "[Rad]"}
        
        self.Sim_config_Kerr.observer.Image_y_angle_max = {"Value":  arctan(self.Nominal_Image_y_max / self.Sim_config_Kerr.observer.Distance["Value"]), "Unit": "[Rad]"}
        self.Sim_config_Kerr.observer.Image_y_angle_min = {"Value":  arctan(self.Nominal_Image_y_min / self.Sim_config_Kerr.observer.Distance["Value"]), "Unit": "[Rad]"}

        self.Sim_config_Kerr.observer.Resolution_x = {"Value": self.Nominal_Resolution_x, "Unit": "[-]"}
        self.Sim_config_Kerr.observer.Resolution_y = {"Value": self.Nominal_Resolution_y, "Unit": "[-]"}

        """ ================================================== Disk ================================================== """
        
        self.Sim_config_Kerr.disk_model.Disk_Model = {"Value": "Novikov-Thorne", "Unit": "[-]"}
        
        self.Sim_config_Kerr.disk_model.NT_disk_params.r_in = {"Value": self.Kerr_metric_instance.get_ISCO()[0], "Unit": "[M]"} 
        self.Sim_config_Kerr.disk_model.NT_disk_params.r_out = {"Value": 25 * self.ADM_Mass, "Unit": "[M]"} 
        
        self.Sim_config_Kerr.disk_model.NT_disk_params.Mag_field_geometry_r     = {"Value": self.B_field_r, "Unit": "[-]"}
        self.Sim_config_Kerr.disk_model.NT_disk_params.Mag_field_geometry_theta = {"Value": self.B_field_theta, "Unit": "[-]"}
        self.Sim_config_Kerr.disk_model.NT_disk_params.Mag_field_geometry_phi   = {"Value": self.B_field_phi, "Unit": "[-]"}
        
        """ =============================================== Integrator =============================================== """

        self.Sim_config_Kerr.geodesic_integrator.Integrator_type = {"Value": "RK78_Fehlberg", "Unit": "[-]"}
        
        self.Sim_config_Kerr.geodesic_integrator.RK_abs_accuracy = {"Value": 1e-12, "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.RK_rel_accuracy = {"Value": 1e-12, "Unit": "[-]"}
        
        self.Sim_config_Kerr.geodesic_integrator.ESDIRK54_abs_accuracy = {"Value": 5e-9, "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.ESDIRK54_rel_accuracy = {"Value": 5e-9, "Unit": "[-]"}
        
        self.Sim_config_Kerr.geodesic_integrator.Step_controller_type  = {"Value": "Gustafsson", "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.max_integration_count = {"Value": 1000000, "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.max_affine_parameter  = {"Value": 1e2 * self.Sim_config_Kerr.observer.Distance["Value"], "Unit": "[-]"}
        
        self.Sim_config_Kerr.geodesic_integrator.max_upper_stepsize = {"Value": 100, "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.init_stepsize = {"Value": 1, "Unit": "[-]"}
        
        self.Sim_config_Kerr.geodesic_integrator.Max_rel_step_increase = {"Value": 1.1, "Unit": "[-]"}
        self.Sim_config_Kerr.geodesic_integrator.Min_rel_step_increase = {"Value": 0.01, "Unit": "[-]"}
        
    def __setup_numerical_metric(self):
        
        self.Sim_config_numerical = Simulation_configurator()
        
        self.Sim_config_numerical.metric_parameters.Numerical_metric_spline_path = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Utilities/Neutron_star.csv"
        self.Sim_config_numerical.metric_parameters.Numerical_stellar_surface_path = "C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Utilities/Neutron_starsurface_data.csv"
        self.Sim_config_numerical.metric_parameters.Numerical_metric_compactification_type = {"Value": "NS_Scheme", "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.Propagate_optical_depth = {"Value": 0, "Unit": "[-]"}
        # self.Sim_config_numerical.disk_model.Enabled_flag = {"Value": 0, "Unit": "[-]"}
        self.Sim_config_numerical.hotspot_model.Enabled_flag = {"Value": 0, "Unit": "[-]"}

        self.Sim_config_numerical.Order_counting_scheme = {"Value": "Equatorial crossing based", "Unit": "[-]"}

        self.Sim_config_numerical.simulation_mode = {"Value": 0, "Unit": "[-]"}

        self.Sim_config_numerical.min_image_order = {"Value": self.min_order, "Unit": "[-]"}
        self.Sim_config_numerical.max_image_order = {"Value": self.max_order, "Unit": "[-]"}

        """ ================================================== The Numerical Metric ================================================== """

        self.Sim_config_numerical.metric_parameters.Metric_type    = {"Value": "Numerical", "Unit": "[-]"}
        
        self.Sim_config_numerical.metric_parameters.Mass           = {"Value": self.ADM_Mass, "Unit": "[M]"}
        self.Sim_config_numerical.metric_parameters.Horizon_radius = {"Value": 0.0, "Unit": "[G/c^2]"}
        self.Sim_config_numerical.metric_parameters.Spin           = {"Value": self.ADM_Ang_Momentum, "Unit": "[M]"}
        
        self.Sim_config_numerical.metric_parameters.Scattering_radius = {"Value": 300 * self.ADM_Mass, "Unit": "[M]"} 
        self.Sim_config_numerical.metric_parameters.Numerical_metric_anzatz_type = {"Value": "Anzatz_2", "Unit": "[-]"} 
        
        self.Sim_config_numerical.metric_parameters.Distance_to_singular_point = {"Value": 0, "Unit": "[M]"}
        
        """ ================================================ Observer ================================================ """
   
        self.Sim_config_numerical.observer.Distance    = {"Value": 1e4 * self.ADM_Mass, "Unit": "[M]"}
        self.Sim_config_numerical.observer.Inclination = {"Value": self.Inclination * pi / 180, "Unit": "[Rad]"}
        self.Sim_config_numerical.observer.Obs_frequency = {"Value": 230e9, "Unit": "[Hz]"}
        
        self.Sim_config_numerical.observer.Cam_rotation_angle = {"Value": 0, "Unit": "[Hz]"}
        self.Sim_config_numerical.observer.Use_angular_coords = {"Value": 1, "Unit": "[M]"}
        
        self.Nominal_Image_x_max = 15 * self.ADM_Mass
        self.Nominal_Image_y_max = 15 * self.ADM_Mass
        
        self.Nominal_Image_x_min = -15 * self.ADM_Mass
        self.Nominal_Image_y_min = -15 * self.ADM_Mass
        
        self.Nominal_Image_x_angle_max = arctan(self.Nominal_Image_x_max / self.Sim_config_numerical.observer.Distance["Value"])
        self.Nominal_Image_y_angle_max = arctan(self.Nominal_Image_y_max / self.Sim_config_numerical.observer.Distance["Value"])
        
        self.Nominal_Image_x_angle_min = arctan(self.Nominal_Image_x_min / self.Sim_config_numerical.observer.Distance["Value"])
        self.Nominal_Image_y_angle_min = arctan(self.Nominal_Image_y_min / self.Sim_config_numerical.observer.Distance["Value"])
         
        """ ================================================== Disk ================================================== """
        
        self.Sim_config_numerical.disk_model.Disk_Model = {"Value": "Novikov-Thorne", "Unit": "[-]"}
        
        self.Sim_config_numerical.disk_model.NT_disk_params.r_in = {"Value": self.r_ISCO, "Unit": "[M]"} 
        self.Sim_config_numerical.disk_model.NT_disk_params.r_out = {"Value": 50 * self.ADM_Mass, "Unit": "[M]"} 
        
        self.Sim_config_numerical.disk_model.NT_disk_params.Mag_field_geometry_r     = {"Value": self.B_field_r, "Unit": "[-]"}
        self.Sim_config_numerical.disk_model.NT_disk_params.Mag_field_geometry_theta = {"Value": self.B_field_theta, "Unit": "[-]"}
        self.Sim_config_numerical.disk_model.NT_disk_params.Mag_field_geometry_phi   = {"Value": self.B_field_phi, "Unit": "[-]"}
        
        """ =============================================== Integrator =============================================== """

        self.Sim_config_numerical.geodesic_integrator.Integrator_type = {"Value": "RK78_Fehlberg", "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.RK_abs_accuracy = {"Value": 1e-10, "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.RK_rel_accuracy = {"Value": 1e-10, "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.ESDIRK54_abs_accuracy = {"Value": 5e-9, "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.ESDIRK54_rel_accuracy = {"Value": 5e-9, "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.Step_controller_type  = {"Value": "Gustafsson", "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.max_integration_count = {"Value": 1000000, "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.max_affine_parameter  = {"Value": 1e2 * self.Sim_config_numerical.observer.Distance["Value"], "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.max_upper_stepsize = {"Value": 100, "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.init_stepsize = {"Value": 1, "Unit": "[-]"}
        
        self.Sim_config_numerical.geodesic_integrator.Max_rel_step_increase = {"Value": 1.1, "Unit": "[-]"}
        self.Sim_config_numerical.geodesic_integrator.Min_rel_step_increase = {"Value": 0.01, "Unit": "[-]"}
        
    def run_Numerical_model_single_geodesic(self, Image_X: float, Image_Y: float):
        
        self.Sim_config_numerical.simulation_mode = {"Value": 2, "Unit": "[-]"}
        self.Sim_config_numerical.sim_mode_2_X_init = {"Value": Image_X, "Unit": "[M]"}
        self.Sim_config_numerical.sim_mode_2_Y_init = {"Value": Image_Y, "Unit": "[M]"}
        
        """ The simulation output file path """
        self.Sim_config_numerical.file_manager.Output_file_directory = self.Output_folder
        self.Sim_config_numerical.simulation_name = {"Value": "Numerical_single_geodesic", "Unit": "[-]"}
        
        self.Sim_config_numerical.generate_simulation_input(Path_to_input_dir = self.Output_folder + self.Sim_config_numerical.simulation_name["Value"],
                                                       Input_file_name = "Numerical_single_geodesic.XML")
        
        filename = self.Output_folder + self.Sim_config_numerical.simulation_name["Value"] + "/Numerical_single_geodesic.XML"
        args = "C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\x64\\Release\\Mjolnir_GRRT.exe -in " + filename + " -print_to_console 1"
        
        sleep(0.1)
           
        subprocess.run(args, shell = True)
        
    def run_Kerr_analog_single_geodesic(self, Image_X: float, Image_Y: float):
        
        self.Sim_config_Kerr.simulation_mode = {"Value": 2, "Unit": "[-]"}
        self.Sim_config_Kerr.sim_mode_2_X_init = {"Value": Image_X, "Unit": "[M]"}
        self.Sim_config_Kerr.sim_mode_2_Y_init = {"Value": Image_Y, "Unit": "[M]"}
        
        """ The simulation output file path """
        self.Sim_config_Kerr.file_manager.Output_file_directory = self.Output_folder
        self.Sim_config_Kerr.simulation_name = {"Value": "Kerr_analog_single_geodesic", "Unit": "[-]"}
        
        self.Sim_config_Kerr.generate_simulation_input(Path_to_input_dir = self.Output_folder + self.Sim_config_Kerr.simulation_name["Value"],
                                                       Input_file_name = "Kerr_analog_single_geodesic.XML")
        
        filename = self.Output_folder + self.Sim_config_Kerr.simulation_name["Value"] + "/Kerr_analog_single_geodesic.XML"
        args = "C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\x64\\Release\\Mjolnir_GRRT.exe -in " + filename + " -print_to_console 1"
        
        sleep(0.1)
           
        subprocess.run(args, shell = True)
        
    def run_Kerr_analog(self):
        
        """ The simulation output file path """
        self.Sim_config_Kerr.file_manager.Output_file_directory = self.Output_folder
        self.Sim_config_Kerr.simulation_name = {"Value": "Kerr_analog", "Unit": "[-]"}
        
        self.Sim_config_Kerr.generate_simulation_input(Path_to_input_dir = self.Output_folder + self.Sim_config_Kerr.simulation_name["Value"],
                                                       Input_file_name = "Kerr_analog.XML")
        
        filename = self.Output_folder + self.Sim_config_Kerr.simulation_name["Value"] + "/Kerr_analog.XML"
        args = "C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\x64\\Release\\Mjolnir_GRRT.exe -in " + filename + " -print_to_console 0"
        
        sleep(0.1)
           
        subprocess.run(args, shell = True)

    def run_numerical_metric_segment(self, Segment_idx):

        glock.acquire()

        """ The segmented observation window """
        Nominal_y_scan_step = (self.Nominal_Image_y_angle_max - self.Nominal_Image_y_angle_min) / (self.Nominal_Resolution_y - 1)
        
        self.Sim_config_numerical.observer.Image_y_angle_max = {"Value": self.Nominal_Image_y_angle_min + (Segment_idx + 1) * ((self.Nominal_Image_y_angle_max - self.Nominal_Image_y_angle_min) / self.Segment_number), "Unit": "[M]"}
        self.Sim_config_numerical.observer.Image_y_angle_min = {"Value": self.Nominal_Image_y_angle_min + (Segment_idx + 0) * ((self.Nominal_Image_y_angle_max - self.Nominal_Image_y_angle_min) / self.Segment_number), "Unit": "[M]"}

        if Segment_idx > 0 and Segment_idx < self.Segment_number - 1:
            self.Sim_config_numerical.observer.Image_y_angle_max["Value"] -= Nominal_y_scan_step / 2
            self.Sim_config_numerical.observer.Image_y_angle_min["Value"] += Nominal_y_scan_step / 2

        elif Segment_idx == self.Segment_number - 1:
            self.Sim_config_numerical.observer.Image_y_angle_min["Value"] += Nominal_y_scan_step / 2

        elif Segment_idx == 0:
            self.Sim_config_numerical.observer.Image_y_angle_max["Value"] -= Nominal_y_scan_step / 2

        self.Sim_config_numerical.observer.Image_x_angle_max = {"Value": self.Nominal_Image_x_angle_max, "Unit": "[M]"}
        self.Sim_config_numerical.observer.Image_x_angle_min = {"Value": self.Nominal_Image_x_angle_min, "Unit": "[M]"}

        self.Sim_config_numerical.observer.Resolution_x = {"Value": self.Nominal_Resolution_x, "Unit": "[-]"}
        self.Sim_config_numerical.observer.Resolution_y = {"Value": int(self.Nominal_Resolution_y / self.Segment_number), "Unit": "[-]"}
        
        """ The simulation output file path """
        self.Sim_config_numerical.file_manager.Output_file_directory = self.Output_folder
        self.Sim_config_numerical.simulation_name = {"Value": "Numerical_Segment_{}".format(Segment_idx), "Unit": "[-]"}
        
        self.Sim_config_numerical.generate_simulation_input(Path_to_input_dir = self.Output_folder + self.Sim_config_numerical.simulation_name["Value"],
                                                            Input_file_name = "Numerical_Segment_{}.XML".format(Segment_idx))
        
        filename =  self.Output_folder + self.Sim_config_numerical.simulation_name["Value"] + "/Numerical_Segment_{}.XML".format(Segment_idx)
        args = "C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\x64\\Release\\Mjolnir_GRRT.exe -in " + filename + " -print_to_console 1"
        
        sleep(0.1)
        glock.release()
           
        subprocess.run(args, shell = False)

    def Combine_segmented_output_files(self):
            
            X_coords: NDArray[float64]      = array([])
            Y_coords: NDArray[float64]      = array([])
            I_Intensity: NDArray[float64]   = array([])
            Q_Intensity: NDArray[float64]   = array([])
            U_Intensity: NDArray[float64]   = array([])
            V_Intensity: NDArray[float64]   = array([])
            Disk_redshift: NDArray[float64] = array([])
            Disk_flux: NDArray[float64]     = array([])
            Celestial_theta: NDArray[float64] = array([])
            Celestial_phi: NDArray[float64]   = array([])

            Source_t: NDArray[float64] = array([])
            Source_r: NDArray[float64] = array([])
            Source_phi: NDArray[float64] = array([])
            Source_p_r: NDArray[float64] = array([])
            Source_p_theta: NDArray[float64] = array([])
            Source_p_phi: NDArray[float64] = array([])
            
            Polarization_vec_X: NDArray[float64] = array([])
            Polarization_vec_Y: NDArray[float64] = array([])

            Raw_simulation_header: str = ""
            NT_model_active: bool = False
            
            for Segment_idx in range(self.Segment_number):

                Output_file_path = self.Output_folder + "\\Numerical_Segment_{}\\Numerical".format(Segment_idx) 
                Sim_parser = Simulation_Parser(Output_file_path)
            
                NT_model_active = Sim_parser.Simulation_metadata["Active disk model"] == "Novikov-Thorne"
                
                X_coords = append(X_coords, Sim_parser.X_coords)
                Y_coords = append(Y_coords, Sim_parser.Y_coords)
                I_Intensity = append(I_Intensity, Sim_parser.I_Intensity)
                Q_Intensity = append(Q_Intensity, Sim_parser.Q_Intensity)
                U_Intensity = append(U_Intensity, Sim_parser.U_Intensity)
                V_Intensity = append(V_Intensity, Sim_parser.V_Intensity)
                Disk_redshift = append(Disk_redshift, Sim_parser.Disk_redshift)
                Disk_flux = append(Disk_flux, Sim_parser.Disk_flux)
                
                Source_t = append(Source_t, Sim_parser.Source_t)
                Source_r = append(Source_r, Sim_parser.Source_r)
                Source_phi = append(Source_phi, Sim_parser.Source_phi)
                Source_p_r = append(Source_p_r, Sim_parser.Source_p_r)
                Source_p_theta = append(Source_p_theta, Sim_parser.Source_p_theta)
                Source_p_phi = append(Source_p_phi, Sim_parser.Source_p_phi)

                Polarization_vec_X = append(Polarization_vec_X, Sim_parser.Polarization_vec_X)
                Polarization_vec_Y = append(Polarization_vec_Y, Sim_parser.Polarization_vec_Y)
                
                Celestial_theta = append(Celestial_theta, Sim_parser.Celestial_theta)
                Celestial_phi = append(Celestial_phi, Sim_parser.Celestial_phi)
                
                Raw_simulation_header_split = Sim_parser.Raw_simulation_header.split("\n")
                Raw_simulation_header_split[13] = Raw_simulation_header_split[13].replace("{} x {}".format(self.Nominal_Resolution_x, int(self.Nominal_Resolution_y / self.Segment_number)), 
                                                                                          "{} x {}".format(self.Nominal_Resolution_x, self.Nominal_Resolution_y))
                
                Raw_simulation_header_split[12] = Raw_simulation_header_split[12].replace(Sim_parser.Simulation_metadata["Observation Window Dimentions (-X,+X,-Y,+Y) [M]"], 
                                                                                         "{},{},{},{}".format(self.Nominal_Image_x_min, self.Nominal_Image_x_max, self.Nominal_Image_y_min, self.Nominal_Image_y_max))
                
                Raw_simulation_header = '\n'.join([x for x in Raw_simulation_header_split if not x == ''])
                
            """ ============================ Flatten all arrays, so I can write in the combined file easily ============================ """
                
            X_coords = X_coords.flatten()
            Y_coords = Y_coords.flatten()
            I_Intensity = I_Intensity.flatten()
            Q_Intensity = Q_Intensity.flatten()
            U_Intensity = U_Intensity.flatten()
            V_Intensity = V_Intensity.flatten()
            Disk_redshift = Disk_redshift.flatten()
            Disk_flux = Disk_flux.flatten()
            Celestial_theta = Celestial_theta.flatten()
            Celestial_phi = Celestial_phi.flatten()
            
            Source_t = Source_t.flatten()
            Source_r = Source_r.flatten()
            Source_phi = Source_phi.flatten()
            Source_p_r = Source_p_r.flatten()
            Source_p_theta = Source_p_theta.flatten()
            Source_p_phi = Source_p_phi.flatten()

            Polarization_vec_X = Polarization_vec_X.flatten()
            Polarization_vec_Y = Polarization_vec_Y.flatten()
                         
            if not os.path.isdir(self.Output_folder + "\\Numerical_results"):
                os.mkdir(self.Output_folder + "\\Numerical_results")
            
            with open(self.Output_folder + "\\Numerical_results\\All_Segments_Results.txt", "w") as file:
                file.write(Raw_simulation_header)
                
                if not NT_model_active:
                
                    file.write("\nImage X Coord [M],Image Y Coord [M],Synchotron Intensity I [Jy/sRad],Synchotron Intensity Q [Jy/sRad],Synchotron Intensity U [Jy/sRad],Synchotron Intensity V [Jy/sRad],Celestial Sphere Crossing Theta [Rad],Celestial Sphere Crossing Phi [Rad]\n")
                
                    for Tuple_to_write in zip(X_coords, Y_coords, I_Intensity, Q_Intensity, U_Intensity, V_Intensity, Celestial_theta, Celestial_phi):
                        file.write("{},{},{},{},{},{},{}, {}\n".format(*Tuple_to_write))

                else:
                    
                    file.write("\nImage X Coord [M],Image Y Coord [M],Disk Redshift [-],Disk Flux [M_dot/M^2],Polarization vector X [-],Polarization vector Y [-],Source t Coord [M],Source r Coord [M],Source phi Coord [Rad],Radial Momentum (covariant),Theta Momentum (covariant),Phi Momentum (covariant),Celestial Sphere Crossing Theta [Rad],Celestial Sphere Crossing Phi [Rad],\n")
                
                    for Tuple_to_write in zip(X_coords, Y_coords, Disk_redshift, Disk_flux, Polarization_vec_X, Polarization_vec_Y, Source_t, 
                                              Source_r, Source_phi, Source_p_r, Source_p_theta, Source_p_phi, Celestial_theta, Celestial_phi):
                        file.write("{},{},{},{},{},{},{},{},{},{},{},{},{},{},\n".format(*Tuple_to_write))

            print("Segments exported to single file in " + self.Output_folder + "\\Numerical_results\\All_Segments_Results.txt")
          
            for Segment_idx in range(self.Segment_number):
                
                shutil.rmtree(self.Output_folder + "\\Numerical_Segment_{}".format(Segment_idx))
                
            print("Temporary folders and results files deleted.")

def init_global_lock(lock):
    global glock
    glock = lock
            
if __name__ == "__main__":

    B_field_list = [[0.0, 1.0, 0.0],]
    
    Inclination_list = [80]
    
    # Sim_instance = Simulation(Inclination = 70, B_field_r = 0.0, B_field_theta = 1.0, B_field_phi = 0.0, Resolution = 256, min_order = 0, max_order = 0)
    # Sim_instance.run_Kerr_analog_single_geodesic(Sim_instance.X_at_EVPA_max_vert_field, Sim_instance.Y_at_EVPA_max_vert_field)
    # Sim_instance.run_Kerr_analog()
          
    for Inclination in Inclination_list:

        for B_field in B_field_list:
    
            Sim_instance = Simulation(Inclination = Inclination, B_field_r = B_field[0], B_field_theta = B_field[1], B_field_phi = B_field[2], Resolution = 256, min_order = 0, max_order = 2)
            
            # if os.path.isfile(Sim_instance.Output_folder + "Numerical_results\\All_Segments_Results.txt"):
            #     continue
            
            Process_lock = multiprocessing.Lock()
            Process_pool = multiprocessing.Pool(processes = Sim_instance.Segment_number, initializer = init_global_lock, initargs = (Process_lock,))
            Process_pool.map(Sim_instance.run_numerical_metric_segment, range(Sim_instance.Segment_number))
            Process_pool.close()
            Process_pool.join()
            
            Sim_instance.Combine_segmented_output_files()
            
    Kerr_analog_processses = []
           
    # for Inclination in Inclination_list:

    #     for B_field in B_field_list:
    
    #         Sim_instance = Simulation(Inclination = Inclination, B_field_r = B_field[0], B_field_theta = B_field[1], B_field_phi = B_field[2], Resolution = 256, min_order = 0, max_order = 10)    
    #         Process = multiprocessing.Process(target = Sim_instance.run_Kerr_analog)
            
    #         # if os.path.isfile(Sim_instance.Output_folder + "Kerr_analog\\Kerr.txt"):
    #         #     continue
                    
    #         Process.start()
    #         Kerr_analog_processses.append(Process)            
            
    # for Process in Kerr_analog_processses:
    #     Process.join()

    