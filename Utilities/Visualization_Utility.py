from Visualizer_Class import Sim_Visualizer
import matplotlib.pyplot as plt
from Support_functions.Parsers import*

if __name__ == "__main__":

    plt.rcParams['axes.titlepad'] = 20
    plt.rcParams['text.usetex'] = True
    plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'

    for sim_run in [""]:

        for inc in [17]:
                
            Ehtim_parser_test = ehtim_Parser("C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\Utilities\\Ehtim\\Ehtim_Output_Data\\a0.9_alpha0.75_dW0.7_mag1e1_sub_17_deg_1.6_scale_simple_1_tv_1_l1_0_fwhm_65_tot_flux_None_fov_mult_1.2\\Polarized_results_blur_full")
            
            print(Ehtim_parser_test.get_total_linear_polarization() * 100)
            print(Ehtim_parser_test.get_net_linear_polarization() * 100)
                     
            fig_title = rf""
                    
            EHT_Array           = ["2017"]
            Sim_path            = f"C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Utilities/Numerical_disk_runs/Paper_sims/a0.9_alpha0.75_dW0.7_mag1e1_sub_17_deg_1.6_scale/"
            Sim_Frequency_Bins  = ["230"] # In units of [GHz]
            
            Visualizer = Sim_Visualizer(Sim_path           = Sim_path, 
                                        Sim_Frequency_Bins = Sim_Frequency_Bins,
                                        Array              = EHT_Array,
                                        Font_size          = 32, 
                                        Label_Pad          = 8, 
                                        Common_file_name   = "All_Segments_Results",
                                        Respect_folder_structure = False)
            
            Figure_path = Sim_path
                          
            #["LP Fraction", "Stokes V","Faraday V Depth", "Faraday Q Depth", "Stokes I"]
            
            for Radiation_Component in ["LP Fraction", "Stokes V"]:
                
                if Radiation_Component == "Stokes I" or Radiation_Component == "LP Fraction":
                    Colormap = "magma"
                else:
                    Colormap = "bwr"
                    
                Visualizer.plot_ray_tracer_results(Save_Figures        = False, 
                                                   Radiation_Component = Radiation_Component,
                                                   Custom_fig_title    = fig_title,
                                                   Use_angular_coords  = True,
                                                   Obs_effective_distance = Visualizer.Units.M87_DISTANCE_GEOMETRICAL,
                                                   Add_Intensity_Slice = False,
                                                   Figure_Path = Figure_path,
                                                   Colormap_str = Colormap,
                                                   Plot_polarization_ticks_from_Stokes = True,
                                                   Export_data_for_Ehtim = True,
                                                   Plot_surface_pattern = True,
                                                   Power = 10)
                
            #     plt.close()
                
            # with open(Figure_path + "Flux.csv", "w") as file:
            #     print("Total flux [mJy] = {}".format(Visualizer.Sim_Parsers[0].get_total_flux(Visualizer.Units.M87_DISTANCE_GEOMETRICAL, unit = "mJy")), file = file)

            # Visualizer.plot_EHTIM_results(Make_contour_plots = True,                                                      
            #                             Contour_specs      = [([0.15,  0.2,  0.3], ["r", "w", "k"]),
            #                                                     ([0.04, 0.06, 0.1], ["r", "w", "k"])],
            #                             Save_Figures       = True,
            #                             Plot_no_blur       = False,
            #                             Custom_fig_title = fig_title) 
                        
            # Visualizer.plot_EHTIM_results(Make_contour_plots = False,                                                      
            #                               Contour_specs      = [], 
            #                               Save_Figures       = True,
            #                               Plot_no_blur       = True,
            #                               Custom_fig_title = fig_title) 
            
            # print(Visualizer.Ehtim_Parsers[0][0].get_total_flux())
        
            # Visualizer.plot_VIDA_style(Center_plot = False, 
            #                            Save_Figures = True, 
            #                            Custom_fig_title = fig_title)

    # Visualizer.create_EHTIM_superposition()

    # Visualizer.plot_superposition(Center_plot = False,
    #                               Save_Figures = True,
    #                               Custom_fig_title = r"Gauss-Bonnet ($\gamma = 1.15$)")

    # Visualizer.compare_superpos_w_single_freq(Contour_specs = [([0.12, 0.2, 0.3], ["b", "r", "w"]),
    #                                                            ([0.12, 0.2, 0.3], ["b", "r", "w"]),
    #                                                            ([0.075, 0.14, 0.3], ["b", "r", "w"])],
    #                                         Save_Figures = True, 
    #                                         Custom_fig_title = r"Gauss-Bonnet ($\gamma = 1.15$)")

    # Visualizer.save_console_log_to_file()

               
    # plt.close("all")
    plt.show()
