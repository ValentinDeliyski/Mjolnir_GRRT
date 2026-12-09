from numpy import array, flip, append, pi, exp, sqrt, cos

from Support_functions.Surface_Cubic_B_spline import Surface_Cubic_B_spline
import matplotlib.pyplot as plt

import xml.etree.cElementTree as ET
import xml.dom.minidom
import csv

from numpy.typing import NDArray

class Numerical_metric_parser_class():

    def __init__(self, 
                 Numerical_metric_path: str, 
                 Stellar_surface_path: str | None, 
                 Grid_R_size: int, 
                 Grid_Theta_size: int,
                 Parse_scalar_field: bool = True,
                 Parse_BH_data: bool = True,
                 Downsampling_factor: int = 1) -> None:
        
        self.RNS_slace_factor = 0.00012241451871365563
        
        if Stellar_surface_path == None:
            self.Parse_surface_file = False
        else:
            self.Parse_surface_file = True
        
        self.Parse_BH_data = Parse_BH_data
        
        """ ====================== Initialize the arrays that hold the metric functions ====================== """
        
        if Parse_BH_data:
            self.GRID_R_SIZE = Grid_R_size
            self.GRID_THETA_SIZE = Grid_Theta_size
        else:
            
            """ The RNS code outputs the metric data in a "transposed" way, relative to the BH codes from Daniela,
                so I have to effectively transpose every array. I find it easiest to swap these variables. """
            
            self.GRID_R_SIZE = Grid_Theta_size
            self.GRID_THETA_SIZE = Grid_R_size
            
        x_coord = []
        theta_coord = []
        F_0 = []
        F_1 = []
        F_2 = []
        W = []
        
        F_0_block = []                    
        F_1_block = []                    
        F_2_block = []                    
        W_block = []  
        x_coord_block = []
        theta_coord_block = []                 
        
        Scalar_field = []
        
        x_coord_surface = []
        mu_coord_surface = []


        self.F_0_test = []
        self.F_1_test = []
        self.F_2_test = []
        self.W_test = []
        self.x_test = []
        self.theta_test = []

        with open(Numerical_metric_path, "r") as file:
            
            for line in file:
                
                Line_contents = line.strip().split(" ")
                Line_contents = [x for x in Line_contents if "" != x]
                
                if Parse_BH_data:        
                            
                    """ Different theta values on the grid are seperated by a "\n" character - parsing it results in an empty list. """
                    if len(Line_contents) == 0:
                        continue
                    
                    x_coord.append(float(Line_contents[0]))
                    theta_coord.append(float(Line_contents[1]))
    
                    F_0.append(exp(2 * float(Line_contents[2])))
                    F_1.append(exp(2 * float(Line_contents[3])))
                    F_2.append(exp(2 * float(Line_contents[4])))
                    W.append(-float(Line_contents[5]))
                
                    if Parse_scalar_field:
                        Scalar_field.append(float(Line_contents[6]))
                        
                else:                
                                        
                    if len(Line_contents) == 1:
                        self.stellar_radius = float(Line_contents[0])
                        continue    
                    
                    """ Different theta values on the grid are seperated by a "\n" character - parsing it results in an empty list. """
                    if len(Line_contents) == 0:
                        
                        x_coord.extend(reversed(x_coord_block))
                        theta_coord.extend(reversed(theta_coord_block))
                                        
                        F_0.extend(reversed(F_0_block))
                        F_1.extend(reversed(F_1_block))
                        F_2.extend(reversed(F_2_block))
                        W.extend(reversed(W_block))
                        
                        x_coord_block = []
                        theta_coord_block = []
                        
                        F_0_block = []
                        F_1_block = []
                        F_2_block = []
                        W_block = []
                        
                        continue
                    
                    if float(Line_contents[2]) < 0.44:
                        continue
                    
                    self.x_test.append(float(Line_contents[2]))
                    self.theta_test.append(float(Line_contents[1]))
                    self.F_0_test.append(exp(float(Line_contents[5]) + float(Line_contents[6])))
                    self.F_1_test.append(exp(2 * float(Line_contents[4])))
                    self.F_2_test.append(exp(float(Line_contents[5]) - float(Line_contents[6])))
                    
                    self.W_test.append(float(Line_contents[7]))
                    
                    x_coord_block.append(float(Line_contents[2]))
                    theta_coord_block.append(float(Line_contents[1]))
                    F_0_block.append(exp(float(Line_contents[5]) + float(Line_contents[6])))
                    F_1_block.append(exp(2 * float(Line_contents[4])))
                    F_2_block.append(exp(float(Line_contents[5]) - float(Line_contents[6])))   
                    W_block.append(float(Line_contents[7]) * self.RNS_slace_factor)
  
        """ The metric is calculated only for theta values in the range [0, pi / 2]. We use the reflection symmetry of the problem to get the rest of the grid. """
        
        """ This exists because I only sample and interpolate points outside the star (x = 0.5), which changes the grid size.
            NOTE: The grid labels here are reversed because of the way RNS orders them in the file. """   
        self.GRID_THETA_SIZE = int(len(x_coord) / self.GRID_R_SIZE)
        
        if Parse_BH_data:
                
            self.x_coord = array(x_coord).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.x_coord = append(self.x_coord, self.x_coord[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.theta_coord = array(theta_coord).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.theta_coord = append(self.theta_coord, flip(pi - self.theta_coord)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.F_0 = array(F_0).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.F_0 = append(self.F_0, flip(self.F_0, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.F_1 = array(F_1).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.F_1 = append(self.F_1, flip(self.F_1, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
            self.F_2 = array(F_2).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.F_2 = append(self.F_2, flip(self.F_2, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
            self.W = array(W).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.W = append(self.W, flip(self.W, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
        else:
            
            self.x_coord = array(x_coord).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.x_coord = append(self.x_coord, self.x_coord[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.theta_coord = array(theta_coord).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.theta_coord = append(self.theta_coord, flip(pi - self.theta_coord)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.F_0 = array(F_0).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.F_0 = append(self.F_0, flip(self.F_0, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]
            
            self.F_1 = array(F_1).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.F_1 = append(self.F_1, flip(self.F_1, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
            self.F_2 = array(F_2).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.F_2 = append(self.F_2, flip(self.F_2, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
            self.W = array(W).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE).T
            self.W = append(self.W, flip(self.W, axis = 0)[1:], axis = 0)[::Downsampling_factor, ::Downsampling_factor]  
            
        if Parse_scalar_field:
        
            Scalar_field = array(Scalar_field).reshape(self.GRID_THETA_SIZE, self.GRID_R_SIZE)
            self.Scalar_field = append(Scalar_field, flip(Scalar_field, axis = 0)[1:], axis = 0)
        
        else:
            
            self.Scalar_field = array([])
            
        if Stellar_surface_path != None:
            
            with open(Stellar_surface_path, "r") as file:
                        
                for line in file:
                    
                    Line_contents = line.strip().split(" ")
                    Line_contents = [x for x in Line_contents if "" != x]
                    
                    """ Different theta values on the grid are seperated by a "\n" character - parsing it results in an empty list. """
                    if len(Line_contents) == 0:
                        continue
                        
                    x_coord_surface.append(float(Line_contents[0]))
                    mu_coord_surface.append(float(Line_contents[1]))
                    
            self.x_coord_surface = array(x_coord_surface)
                             
            self.mu_coord_surface = array(mu_coord_surface)
            
        else:
            
            self.x_coord_surface = array([])
                                         
            self.mu_coord_surface = array([])
            
        if not Parse_BH_data:
            """ Reverse the swapping of the grid sizes I did, as now everything is ordered the way the ray tracer expects """
            
            self.GRID_R_SIZE, self.GRID_THETA_SIZE =  self.GRID_THETA_SIZE, self.GRID_R_SIZE
        
    def get_parsed_results(self) -> tuple[NDArray, ...]:
        
        return self.x_coord, self.theta_coord, self.F_0, self.F_1, self.F_2, self.W, self.Scalar_field, self.x_coord_surface, self.mu_coord_surface # type: ignore
        
    def export_metric_data_to_csv(self, Metric_name: str):
        
        with open(Metric_name + ".csv", "w", newline = "") as csvfile:
            
            raw_x_data = self.x_coord.flatten()
            raw_theta_data = self.theta_coord.flatten()
            raw_F_0_data = self.F_0.flatten()
            raw_F_1_data = self.F_1.flatten()
            raw_F_2_data = self.F_2.flatten()
            raw_W_data = self.W.flatten()
            
            if not self.Parse_BH_data:
                csvfile.write(f"# r_star = {self.stellar_radius}\n")
                
            csvfile.write(f"# x_grid_size = {self.GRID_R_SIZE}\n")
            csvfile.write(f"# max_x = {raw_x_data.max()}\n")
            csvfile.write(f"# min_x = {raw_x_data.min()}\n")
            csvfile.write(f"# theta_grid_size = {2 * self.GRID_THETA_SIZE - 1}\n")
            csvfile.write(f"# max_theta = {raw_theta_data.max()}\n")
            csvfile.write(f"# min_theta = {raw_theta_data.min()}\n")
            csvfile.write("x,theta,F_0,F_1,F_2,W\n")
            
            csv_writer = csv.writer(csvfile, delimiter=",")
            for idx in range(len(raw_x_data)):
                csv_writer.writerow([raw_x_data[idx], raw_theta_data[idx], raw_F_0_data[idx], raw_F_1_data[idx], raw_F_2_data[idx], raw_W_data[idx]])
    
    def export_surface_data_to_csv(self, Metric_name: str):
        
        with open(Metric_name + "surface_data.csv", "w", newline = "") as csvfile:
        
            csvfile.write(f"# surface_grid_size = {len(self.x_coord_surface)}\n")
            csvfile.write(f"# max_mu = {self.mu_coord_surface.max()}\n")
            csvfile.write(f"# min_mu = {self.mu_coord_surface.min()}\n")
            csvfile.write("x,mu\n")
            
            csv_writer = csv.writer(csvfile, delimiter=",")
            for idx in range(len(self.x_coord_surface)):
                csv_writer.writerow([self.x_coord_surface[idx], self.mu_coord_surface[idx]])
                
if __name__ == "__main__":
    
    Numerical_metric_parser = Numerical_metric_parser_class(Numerical_metric_path = "Numerical_metrics/BH_w_Synchronized_hair/Zero_curvature/rh=0.2_om=0.895538415462029_h0=0.0154793323527768.dat", 
                                                            Stellar_surface_path = None, 
                                                            Grid_R_size = 251, 
                                                            Grid_Theta_size = 30,
                                                            Parse_BH_data = True,
                                                            Parse_scalar_field = False,
                                                            Downsampling_factor = 1) 
    
    x_coord, theta_coord, F_0, F_1, F_2, W, Scalar_field, x_coord_surface, mu_coord_surface = Numerical_metric_parser.get_parsed_results()
    
    # x_test = array(Numerical_metric_parser.x_test).reshape(Numerical_metric_parser.GRID_R_SIZE, Numerical_metric_parser.GRID_THETA_SIZE).T
    # theta_test = array(Numerical_metric_parser.theta_test).reshape(Numerical_metric_parser.GRID_R_SIZE, Numerical_metric_parser.GRID_THETA_SIZE).T
    # W_test = array(Numerical_metric_parser.W_test).reshape(Numerical_metric_parser.GRID_R_SIZE, Numerical_metric_parser.GRID_THETA_SIZE).T
    # F_1_test = array(Numerical_metric_parser.F_1_test).reshape(Numerical_metric_parser.GRID_R_SIZE, Numerical_metric_parser.GRID_THETA_SIZE).T
    
    Numerical_metric_parser.export_metric_data_to_csv("Galin_zero_curvature_config_V")
    # Numerical_metric_parser.export_surface_data_to_csv("Neutron_star")
    
    # plt.plot(x_coord_surface * sqrt(1 - mu_coord_surface**2), x_coord_surface * mu_coord_surface)
    # plt.xlim([0, 0.55])
    # plt.ylim([0, 0.55])
    # plt.show()
        
    # F_0_spline_instance = Surface_Cubic_B_spline(x_grid = theta_coord, 
    #                                              y_grid = x_coord, 
    #                                              z_grid = F_0, 
    #                                              X_patch_number = x_coord.shape[0], 
    #                                              Y_patch_number = x_coord.shape[1])
    
    # F_1_spline_instance = Surface_Cubic_B_spline(x_grid = theta_coord, 
    #                                              y_grid = x_coord, 
    #                                              z_grid = F_1, 
    #                                              X_patch_number = x_coord.shape[0], 
    #                                              Y_patch_number = x_coord.shape[1])
    
    # F_2_spline_instance = Surface_Cubic_B_spline(x_grid = theta_coord, 
    #                                              y_grid = x_coord, 
    #                                              z_grid = F_2, 
    #                                              X_patch_number = x_coord.shape[0], 
    #                                              Y_patch_number = x_coord.shape[1])
    
    # W_spline_instance = Surface_Cubic_B_spline(x_grid = theta_coord, 
    #                                            y_grid = x_coord, 
    #                                            z_grid = W, 
    #                                            X_patch_number = x_coord.shape[0], 
    #                                            Y_patch_number = x_coord.shape[1])

    # Theta_surface, Radial_surface, F_0_surface = F_0_spline_instance.evaluate_spline(Patch_discretization = 15)
    # Theta_surface, Radial_surface, F_1_surface = F_1_spline_instance.evaluate_spline(Patch_discretization = 15)
    # Theta_surface, Radial_surface, F_2_surface = F_2_spline_instance.evaluate_spline(Patch_discretization = 15)
    # Theta_surface, Radial_surface, W_surface = W_spline_instance.evaluate_spline(Patch_discretization = 15)
    
    # _, (ax1, ax2, ax3, ax4) = plt.subplots(ncols = 4, nrows = 1, subplot_kw = dict(projection = '3d'))
    
    # ax1.plot_surface(Radial_surface, Theta_surface, F_0_surface, color = 'orange') 
    
    
    # ax1.plot_surface(x_coord, theta_coord, F_0, color = 'blue') 
    
    # ax1.set_xlabel('x')
    # ax1.set_ylabel('y')
    # ax1.set_zlabel('z') # type: ignore
    # # ax1.set_xlim(0,1)  # type: ignore
    # # ax1.set_ylim(0,3.14)  # type: ignore
    
    # ax2.plot_surface(Radial_surface, Theta_surface, F_1_surface, color = 'orange') 
    # ax2.plot_surface(x_test, theta_test, F_1_test, color = 'blue')
    
    # ax2.set_xlabel('x')
    # ax2.set_ylabel('y')
    # ax2.set_zlabel('z') # type: ignore
    # # ax2.set_xlim(0,1)  # type: ignore
    # # ax2.set_ylim(0,3.14)  # type: ignore
    
    # ax3.plot_surface(Radial_surface, Theta_surface, F_2_surface, color = 'orange') 
    # ax3.plot_surface(x_coord, theta_coord, F_2, color = 'blue')
    
    # ax3.set_xlabel('x')
    # ax3.set_ylabel('y')
    # ax3.set_zlabel('z') # type: ignore
    # # ax3.set_xlim(0,1)  # type: ignore
    # # ax3.set_ylim(0,3.14)  # type: ignore
    
    # ax4.plot_surface(Radial_surface, Theta_surface, W_surface, color = 'orange') 
    # ax4.plot_surface(x_test, theta_test, W_test, color = 'blue') 
    
    # ax4.set_xlabel('x')
    # ax4.set_ylabel('y')
    # ax4.set_zlabel('z') # type: ignore
    # # ax4.set_xlim(0,1)  # type: ignore
    # # ax4.set_ylim(0,3.14)  # type: ignore
    
    # plt.show()
    