from Visualizer_Class import Sim_Visualizer
import matplotlib.pyplot as plt
from Support_functions.Parsers import*

if __name__ == "__main__":

    plt.rcParams['axes.titlepad'] = 20
    plt.rcParams['text.usetex'] = True
    plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'

    for sim_run in ["a0.5_alpha0.5_dW0.5_mag1e1_sub",]:

        for inc in [17]:
                
            fig_title = rf""
                    
            EHT_Array           = ["2017"]
            Sim_path            = f"C:/Users/Valur/Documents/Repos/Mjolnir_GRRT/Utilities/Numerical_metric_runs/Neutron_Stars/Config_I_80_deg_B_0.0_1.0_0.0_min_order_0_max_more_order_2/Numerical_results/"
            Sim_Frequency_Bins  = ["230"] # In units of [GHz]
            
            Visualizer = Sim_Visualizer(Sim_path           = Sim_path, 
                                        Sim_Frequency_Bins = Sim_Frequency_Bins,
                                        Array              = EHT_Array,
                                        Font_size          = 32, 
                                        Label_Pad          = 8, 
                                        Common_file_name   = "All_Segments_Results",
                                        Respect_folder_structure = False)
            
            Figure_path = f"C:\\Users\\Valur\\Documents\\Repos\\Mjolnir_GRRT\\Utilities\\Numerical_disk_runs\\Figures\\{sim_run}\\M87_mass_{inc}_deg\\"
                
            for Radiation_Component in ["Pattern"]:
                
                if Radiation_Component == "Stokes I" or Radiation_Component == "LP Fraction":
                    Colormap = "hot"
                else:
                    Colormap = "seismic"
                    
                Colormap = "hot"
                Visualizer.plot_ray_tracer_results(Save_Figures        = False, 
                                                   Radiation_Component = Radiation_Component,
                                                   Custom_fig_title    = fig_title,
                                                   Use_angular_coords  = False,
                                                   Obs_effective_distance = Visualizer.Units.M87_DISTANCE_GEOMETRICAL,
                                                   Add_Intensity_Slice = False,
                                                   Figure_Path = Figure_path,
                                                   Colormap_str = Colormap,
                                                   Plot_polarization_ticks_from_Stokes = False,
                                                   Export_data_for_Ehtim = False,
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
