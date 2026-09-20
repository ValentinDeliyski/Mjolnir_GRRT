#include "Input_parser.h"
#include "tinyxml2.h"
#include "rapidcsv.h"
#include <optional>

Return_Values static parse_hotspot_params(tinyxml2::XMLElement* Hotspot_element, Hotspot_model_parameters_type *Hotspot_params) {

    Hotspot_params->Enable_flag = std::stoi(Hotspot_element->Attribute("Enabled_Flag"));

    if (0 == Hotspot_params->Enable_flag) {

        return OK;

    }

    tinyxml2::XMLElement* temp_param_var;

    // -------------------- The threshold relative density
    temp_param_var = Hotspot_element->FirstChildElement("Threshold_relative_density");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot threshold relative density!" << "\n"; return ERROR; }
    Hotspot_params->Threshold_relative_density = std::stod(temp_param_var->GetText());

    // -------------------- The ensamble type

    temp_param_var = Hotspot_element->FirstChildElement("Ensamble_type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot ensamble type!" << "\n"; return ERROR; }
    std::string Ensamble_type_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Kappa")) { Hotspot_params->Ensamble_type = e_Kappa_ensamble; }

    else if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Thermal")) { Hotspot_params->Ensamble_type = e_Thermal_ensamble; }

    else if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Phenomenological")) { Hotspot_params->Ensamble_type = e_Phenomenological_ensamble; }

    else { std::cout << "Unsupported ensamble type for the hotspot!" << "\n"; return ERROR; }
    
    // -------------------- The density profile

    temp_param_var = Hotspot_element->FirstChildElement("Density_profile");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density profile type!" << "\n"; return ERROR; }
    std::string Density_type_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Density_type_string.c_str()), "Gaussian")) { Hotspot_params->Density_profile_type = e_Gaussian; }

    else if (0 == strcmp(static_cast<const char*>(Density_type_string.c_str()), "Sphere")) { Hotspot_params->Density_profile_type = e_Spherical; }

    else if (0 == strcmp(static_cast<const char*>(Density_type_string.c_str()), "Hybrid_power_law_gaussian")) { Hotspot_params->Density_profile_type = e_Hybrid_power_gaussian; }

    else { std::cout << "Unsupported density profile type for the hotspot!" << "\n"; return ERROR; }

    // -------------------- The temperature profile

    temp_param_var = Hotspot_element->FirstChildElement("Temperature_profile");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot temperature profile type!" << "\n"; return ERROR; }
    std::string Temperature_type_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Temperature_type_string.c_str()), "Gaussian")) { Hotspot_params->Temperature_profile_type = e_Gaussian; }

    else if (0 == strcmp(static_cast<const char*>(Temperature_type_string.c_str()), "Sphere")) { Hotspot_params->Temperature_profile_type = e_Spherical; }

    else if (0 == strcmp(static_cast<const char*>(Temperature_type_string.c_str()), "Hybrid_power_law_gaussian")) { Hotspot_params->Temperature_profile_type = e_Hybrid_power_gaussian; }

    else { std::cout << "Unsupported temperature profile type for the hotspot!" << "\n"; return ERROR; }

    // -------------------- The velocity profile

    temp_param_var = Hotspot_element->FirstChildElement("Velocity_profile");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot velocity profile node!" << "\n"; return ERROR; }

    temp_param_var = Hotspot_element->FirstChildElement("Velocity_profile")->FirstChildElement("Type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot velocity profile type!" << "\n"; return ERROR; }
    std::string Velocity_profile_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "Theta Dependant")) { Hotspot_params->Velocity_profile_type = e_Theta_dependant; }

    else if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "Keplarian")) { Hotspot_params->Velocity_profile_type = e_Keplarian; }

    else if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "Circular Fixed Rate")) { Hotspot_params->Velocity_profile_type = e_Circular_fixed_rate; }

    else{std::cout << "Unsupported velocity profile type for the hotspot!" << "\n"; return ERROR; }

    // -------------------- The density sclae factor
    temp_param_var = Hotspot_element->FirstChildElement("Density_scale_factor");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density scale factor!" << "\n"; return ERROR; }
    Hotspot_params->Electron_density_scale = std::stod(temp_param_var->GetText());

    // -------------------- The density sclae factor
    temp_param_var = Hotspot_element->FirstChildElement("Temperature_scale_factor");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot temperature scale factor!" << "\n"; return ERROR; }
    Hotspot_params->Electron_temperature_scale = std::stod(temp_param_var->GetText());

    // -------------------- The magnetic field geometry r component
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_geometry_r");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field geometry r component!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_geometry[e_r - 1] = std::stod(temp_param_var->GetText());

    // -------------------- The magnetic field geometry theta component
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_geometry_theta");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field geometry theta component!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_geometry[e_theta - 1] = std::stod(temp_param_var->GetText());

    // -------------------- The magnetic field geometry phi component
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_geometry_phi");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field geometry phi component!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_geometry[e_phi - 1] = std::stod(temp_param_var->GetText());

    Hotspot_params->Init_Position[e_t] = 0.0;

    // -------------------- The distance to the hotspot center
    temp_param_var = Hotspot_element->FirstChildElement("Distance");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the distance to the hotspot center!" << "\n"; return ERROR; }
    Hotspot_params->Init_Position[e_r] = std::stod(temp_param_var->GetText());

    // -------------------- The hotspot inclination
    temp_param_var = Hotspot_element->FirstChildElement("Inclination");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot inclination!" << "\n"; return ERROR; }
    Hotspot_params->Init_Position[e_theta] = std::stod(temp_param_var->GetText());

    // -------------------- The hotspot azimuth
    temp_param_var = Hotspot_element->FirstChildElement("Azimuth");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot Azimuth!" << "\n"; return ERROR; }
    Hotspot_params->Init_Position[e_phi] = std::stod(temp_param_var->GetText());

    // -------------------- The magnetization
    temp_param_var = Hotspot_element->FirstChildElement("Magnetization");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetization!" << "\n"; return ERROR; }
    Hotspot_params->Magnetization = std::stod(temp_param_var->GetText());

    /* ================================== The gaussian profile parameters ================================== */

    tinyxml2::XMLElement* Gaussian_node = Hotspot_element->FirstChildElement("Gaussian_profile");
    tinyxml2::XMLElement* Spherical_node = Hotspot_element->FirstChildElement("Spherical_profile");
    tinyxml2::XMLElement* Hybrid_node = Hotspot_element->FirstChildElement("Hybrid_power_law_gaussian_profile");

    if (e_Gaussian == Hotspot_params->Density_profile_type) {

        if (Gaussian_node == nullptr) { std::cout << "Failed to parse the hotspot gaussian profile node!" << "\n"; return ERROR; }

        // -------------------- The Gaussian density standard deviation
        temp_param_var = Gaussian_node->FirstChildElement("Density_spread");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density Gaussian spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Density_gaussian_spread = std::stod(temp_param_var->GetText());

    }
    else if (e_Hybrid_power_gaussian == Hotspot_params->Density_profile_type) {

        if (Hybrid_node == nullptr) { std::cout << "Failed to parse the hotspot hybrid profile node!" << "\n"; return ERROR; }

        // -------------------- The Gaussian density standard deviation
        temp_param_var = Hybrid_node->FirstChildElement("Density_spread");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density Gaussian spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Density_gaussian_spread = std::stod(temp_param_var->GetText());

        // -------------------- The radial power law exponent
        temp_param_var = Hybrid_node->FirstChildElement("Density_power_law_power");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density power law exponent!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Density_power_law_power = std::stod(temp_param_var->GetText());

        // -------------------- The radial power law scale
        temp_param_var = Hybrid_node->FirstChildElement("Density_power_law_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot density power law scale spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Density_power_law_scale = std::stod(temp_param_var->GetText());

    }

    if (e_Gaussian == Hotspot_params->Temperature_profile_type) {

        if (Gaussian_node == nullptr) { std::cout << "Failed to parse the temperature Gaussian profile node!" << "\n"; return ERROR; }

        // -------------------- The Gaussian temperature standard devivation
        temp_param_var = Gaussian_node->FirstChildElement("Temperature_spread");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the temperature Gaussian spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Temperature_gaussian_spread = std::stod(temp_param_var->GetText());


    }
    else if (e_Hybrid_power_gaussian == Hotspot_params->Temperature_profile_type) {

        if (Hybrid_node == nullptr) { std::cout << "Failed to parse the hotspot hybrid profile node!" << "\n"; return ERROR; }

        // -------------------- The Gaussian density standard deviation
        temp_param_var = Hybrid_node->FirstChildElement("Temperature_spread");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot temperature Gaussian spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Temperature_gaussian_spread = std::stod(temp_param_var->GetText());

        // -------------------- The radial power law exponent
        temp_param_var = Hybrid_node->FirstChildElement("Temperature_power_law_power");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot temperature power law exponent!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Temperature_power_law_power = std::stod(temp_param_var->GetText());

        // -------------------- The radial power law scale
        temp_param_var = Hybrid_node->FirstChildElement("Temperature_power_law_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot temperature power law scale spread!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Temperature_power_law_scale = std::stod(temp_param_var->GetText());

    }

    if (e_Spherical == Hotspot_params->Temperature_profile_type || e_Spherical == Hotspot_params->Density_profile_type) {

        if (Spherical_node == nullptr) { std::cout << "Failed to parse the temperature spherical profile node!" << "\n"; return ERROR; }

        // -------------------- The Spherical radius
        temp_param_var = Spherical_node->FirstChildElement("Radius");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Spherical hotspot radius!" << "\n"; return ERROR; }
        Hotspot_params->Profile_params.Radius = std::stod(temp_param_var->GetText());

    }

    // -------------------- The Temporal spread
    temp_param_var = Hotspot_element->FirstChildElement("Temporal_spread");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the temporal spread!" << "\n"; return ERROR; }
    Hotspot_params->Profile_params.Temporal_gaussian_spread = std::stod(temp_param_var->GetText());

    // -------------------- The Coordiante time at max emission
    temp_param_var = Hotspot_element->FirstChildElement("Coord_time_at_max");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the coordiante time at max emission!" << "\n"; return ERROR; }
    Hotspot_params->Profile_params.Coord_time_offset = std::stod(temp_param_var->GetText());

    // -------------------- The hotspot Magnetic field magnitude profile enum
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_magnitude_profile");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field geometry enum!" << "\n"; return ERROR; }
    std::string Mag_field_magnitude_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Power_law_based")) { Hotspot_params->e_Mag_field_magnitude_profile = Power_law_based; }

    else if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Magnetization_based")) { Hotspot_params->e_Mag_field_magnitude_profile = Magnetization_based; }

    else { std::cout << "Unsupported velocity profile type for the disk!" << "\n"; return ERROR; }

    // -------------------- The disk Magnetic field radial scale
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_radial_scale");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field radial scale!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_r_0 = std::stod(temp_param_var->GetText());

    // -------------------- The disk Magnetic field geometry enum
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_geometry");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field geometry enum!" << "\n"; return ERROR; }
    std::string Mag_field_geometry_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Toroidal")) { Hotspot_params->e_Mag_field_geometry = Toroidal; }

    else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Vertical")) { Hotspot_params->e_Mag_field_geometry = Vertical; }

    else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Constant")) { Hotspot_params->e_Mag_field_geometry = Constant; }

    else { std::cout << "Unsupported velocity profile type for the disk!" << "\n"; return ERROR; }

    // -------------------- The hotspot Magnetic field magnitude scale
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_magnitude_scale");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field scale!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_B_0 = std::stod(temp_param_var->GetText());

    // -------------------- The hotspot Magnetic field power law power
    temp_param_var = Hotspot_element->FirstChildElement("Mag_field_power");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the hotspot magnetic field power law power!" << "\n"; return ERROR; }
    Hotspot_params->Mag_field_power = std::stod(temp_param_var->GetText());

    return OK;

}

Return_Values static parse_disk_params(tinyxml2::XMLElement* Accretion_disk_element, Disk_model_parameters_type* Disk_params) {

    Disk_params->Enable_flag = std::stoi(Accretion_disk_element->Attribute("Enabled_Flag"));

    if (0 == Disk_params->Enable_flag) {

        return OK;

    }

    tinyxml2::XMLElement* temp_param_var; 

    /* ======================================== Common paramaters ======================================== */

    tinyxml2::XMLElement* Common_paramaters_element = Accretion_disk_element->FirstChildElement("Common_parameters");
    if (Common_paramaters_element == nullptr) { std::cout << "Failed to find the common parameters element!" << "\n"; return ERROR; }

    // -------------------- The disk model
    temp_param_var = Common_paramaters_element->FirstChildElement("Disk_Model");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk model!" << "\n"; return ERROR; }
    std::string Profile_type_string = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Phenom_RIAF_1")) { Disk_params->e_Disk_model = e_Phenom_RIAF_1; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Phenom_RIAF_2")) { Disk_params->e_Disk_model = e_Phenom_RIAF_2; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Phenom_RIAF_3")) { Disk_params->e_Disk_model = e_Phenom_RIAF_3; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Colab_test_1")) { Disk_params->e_Disk_model = e_Colab_test_1; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Novikov-Thorne")) { Disk_params->e_Disk_model = e_Novikov_Thorne; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Debug_constant_density")) { Disk_params->e_Disk_model = e_Debug_constant_density; }

    else if (0 == strcmp(static_cast<const char*>(Profile_type_string.c_str()), "Numerical")) { Disk_params->e_Disk_model = e_Numerical; }

    else { std::cout << "Unsupported disk model!" << "\n"; return ERROR; }

    if (Disk_params->e_Disk_model != e_Novikov_Thorne) {

        if (Disk_params->e_Disk_model != e_Numerical) {

            // -------------------- The maximum density
            // In the case of a numerical disk this is read from the density XML file
            temp_param_var = Common_paramaters_element->FirstChildElement("Max_density");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk max density!" << "\n"; return ERROR; }
            Disk_params->Max_disk_density = std::stod(temp_param_var->GetText());

        }

        // -------------------- r_ISCO
        temp_param_var = Common_paramaters_element->FirstChildElement("r_ISCO");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse r_ISCO!" << "\n"; return ERROR; }
        Disk_params->r_ISCO = std::stod(temp_param_var->GetText());

        // -------------------- The angular momentum below ISCO
        temp_param_var = Common_paramaters_element->FirstChildElement("Ang_momentum_below_ISCO");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the angular momentum below ISCO!" << "\n"; return ERROR; }
        Disk_params->Ang_momentum_below_ISCO = std::stod(temp_param_var->GetText());

        // -------------------- The angular momentum exponent
        temp_param_var = Common_paramaters_element->FirstChildElement("Ang_momentum_exponent");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the angular momentum exponent!" << "\n"; return ERROR; }
        Disk_params->Ang_momentum_exponent = std::stod(temp_param_var->GetText());

        // -------------------- The threshold relative density
        temp_param_var = Common_paramaters_element->FirstChildElement("Threshold_relative_density");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk threshold relative density!" << "\n"; return ERROR; }
        Disk_params->Threshold_relative_density = std::stod(temp_param_var->GetText());

        // -------------------- The ensamble type
        temp_param_var = Common_paramaters_element->FirstChildElement("Ensamble_type");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk ensamble type!" << "\n"; return ERROR; }
        std::string Ensamble_type_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Kappa")) { Disk_params->Ensamble_type = e_Kappa_ensamble; }

        else if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Thermal")) { Disk_params->Ensamble_type = e_Thermal_ensamble; }

        else if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Phenomenological")) { Disk_params->Ensamble_type = e_Phenomenological_ensamble; }

        else if (0 == strcmp(static_cast<const char*>(Ensamble_type_string.c_str()), "Debug_constant_functions")) { Disk_params->Ensamble_type = e_Debug_constant_functions; }

        else { std::cout << "Unsupported ensamble type for the disk!" << "\n"; return ERROR; }

        // -------------------- The velocity profile
        temp_param_var = Common_paramaters_element->FirstChildElement("Velocity_profile");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk velocity profile node!" << "\n"; return ERROR; }

        temp_param_var = Common_paramaters_element->FirstChildElement("Velocity_profile")->FirstChildElement("Type");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk velocity profile type!" << "\n"; return ERROR; }
        std::string Velocity_profile_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "Theta Dependant")) { Disk_params->Velocity_profile_type = e_Theta_dependant; }

        else if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "Keplarian")) { Disk_params->Velocity_profile_type = e_Keplarian; }

        else if (0 == strcmp(static_cast<const char*>(Velocity_profile_string.c_str()), "von_Zeipel_cylinder")) { Disk_params->Velocity_profile_type = e_von_Zeipel_cylinder; }

        else { std::cout << "Unsupported velocity profile type for the disk!" << "\n"; return ERROR; }

    }

    /* ====================================================== Parameters for the specific disk models ====================================================== */

    tinyxml2::XMLElement* Disk_data_element{};
    tinyxml2::XMLElement* Parameters_element{};
    tinyxml2::XMLElement* Density_data_element{};
    tinyxml2::XMLElement* Radial_grid_element{};
    tinyxml2::XMLElement* Z_coord_grid_element{};

    tinyxml2::XMLElement* Disk_model_element{};

    tinyxml2::XMLDocument Density_XML{};
    tinyxml2::XMLError e_parse_result{};

    std::string Mag_field_geometry_string{};
    std::string Mag_field_magnitude_string{}; 
    std::string Density_spline_type{};

    size_t Data_length{};
    size_t Grid_size{};

    switch (Disk_params->e_Disk_model) {

    case e_Novikov_Thorne:

        Disk_model_element = Accretion_disk_element->FirstChildElement("Novikov_Thorne_profile");
        if (Disk_model_element == nullptr) { std::cout << "Failed to find the Novikov-Thorne disk model element!" << "\n"; return ERROR; }

        temp_param_var = Disk_model_element->FirstChildElement("r_in");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the inner Novikov-Thorne radius!" << "\n"; return ERROR; }
        Disk_params->Novikov_Thorne_params.r_in = std::stod(temp_param_var->GetText());

        temp_param_var = Disk_model_element->FirstChildElement("r_out");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the inner Novikov-Thorne radius!" << "\n"; return ERROR; }
        Disk_params->Novikov_Thorne_params.r_out = std::stod(temp_param_var->GetText());

        // -------------------- The disk magnetic field geometry r component
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_r");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry r component!" << "\n"; return ERROR; }
        Disk_params->Novikov_Thorne_params.Mag_field_geometry[e_r - 1] = std::stod(temp_param_var->GetText());

        // -------------------- The disk magnetic field geometry theta component
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_theta");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry theta component!" << "\n"; return ERROR; }
        Disk_params->Novikov_Thorne_params.Mag_field_geometry[e_theta - 1] = std::stod(temp_param_var->GetText());

        // -------------------- The disk magnetic field geometry phi component 
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_phi");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry phi component!" << "\n"; return ERROR; }
        Disk_params->Novikov_Thorne_params.Mag_field_geometry[e_phi - 1] = std::stod(temp_param_var->GetText());

        return OK;
       

    case e_Numerical:

        Disk_model_element = Accretion_disk_element->FirstChildElement("Numerical_disk_profile");
        if (Disk_model_element == nullptr) { std::cout << "Failed to find the numerical disk model element!" << "\n"; return ERROR; }

        // --------------------  The density spline type
        Density_spline_type = Disk_model_element->FirstChildElement("Spline_type")->GetText();

        if (0 == strcmp(static_cast<const char*>(Density_spline_type.c_str()), "Custom_cubic")) {

            Disk_params->Numerical_disk_params.e_Spline_type = Custom_cubic;

        }
        else if (0 == strcmp(static_cast<const char*>(Density_spline_type.c_str()), "GSL_cubic")) {

            Disk_params->Numerical_disk_params.e_Spline_type = GSL_cubic;

        }
        else if (0 == strcmp(static_cast<const char*>(Density_spline_type.c_str()), "GSL_linear")) {

            Disk_params->Numerical_disk_params.e_Spline_type = GSL_linear;
        }
        else { std::cout << "Unsuppored disk spline type! \n"; return ERROR; }

        // --------------------  The density data XML path
        temp_param_var = Disk_model_element->FirstChildElement("Numerical_XML_path");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical metric XML file path!" << "\n"; return ERROR; }
        Disk_params->Numerical_disk_params.Density_file_path = temp_param_var->GetText();

        // --------------------  Load the data XML
        e_parse_result = Density_XML.LoadFile(Disk_params->Numerical_disk_params.Density_file_path.c_str());
        if (e_parse_result != tinyxml2::XML_SUCCESS) { return ERROR; }

        Disk_data_element = Density_XML.FirstChildElement("Numerical_disk_data");
        if (Disk_data_element == nullptr) { std::cout << "Failed to parse the numerical disk data node!" << "\n"; return ERROR; }

        Parameters_element = Disk_data_element->FirstChildElement("Parameters");
        if (Parameters_element == nullptr) { std::cout << "Failed to parse the numerical disk parameters node!" << "\n"; return ERROR; }

            // -------------------- The density polytrope coefficient
            temp_param_var = Parameters_element->FirstChildElement("Geometric_K_rho");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical disk polytrope coefficient!" << "\n"; return ERROR; }
            Disk_params->Numerical_disk_params.Density_Polytrope_coeff = std::stod(temp_param_var->GetText());

            // --------------------  The density polytrope index
            temp_param_var = Parameters_element->FirstChildElement("Gamma_rho");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical disk polytrope index!" << "\n"; return ERROR; }
            Disk_params->Numerical_disk_params.Density_Polytrope_index = std::stod(temp_param_var->GetText());

            // -------------------- The magnetic polytrope coefficient
            temp_param_var = Parameters_element->FirstChildElement("Geometric_K_mag");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical disk polytrope coefficient!" << "\n"; return ERROR; }
            Disk_params->Numerical_disk_params.Mag_pressure_Polytrope_coeff = std::stod(temp_param_var->GetText());

            // --------------------  The magnetic polytrope index
            temp_param_var = Parameters_element->FirstChildElement("Gamma_mag");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical disk polytrope index!" << "\n"; return ERROR; }
            Disk_params->Numerical_disk_params.Mag_pressure_Polytrope_index = std::stod(temp_param_var->GetText());

            // --------------------  The central disk density
            temp_param_var = Parameters_element->FirstChildElement("Geometric_Central_Density");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical disk polytrope index!" << "\n"; return ERROR; }
            Disk_params->Max_disk_density = std::stod(temp_param_var->GetText());

        // -------------------- The Raw density data
        Density_data_element = Disk_data_element->FirstChildElement("Density");
        if (Density_data_element == nullptr) { std::cout << "Failed to parse the numerical disk density data!" << "\n"; return ERROR; }

        Data_length = std::stoi(Density_data_element->Attribute("Component_number"));
        Disk_params->Numerical_disk_params.Density_data = std::make_shared<double[]>(Data_length);

        for (size_t idx = 0; idx < Data_length; idx++) {

            temp_param_var = Density_data_element->FirstChildElement(("Component_idx_" + std::to_string(idx)).c_str());
            if (temp_param_var == nullptr) { std::cout << std::format("Failed to parse the numerical disk density data at idx {}! \n", idx); return ERROR; }

            Disk_params->Numerical_disk_params.Density_data[idx] = std::stod(temp_param_var->GetText());

        }

        // -------------------- The rho coordinate grid 

        Radial_grid_element = Disk_data_element->FirstChildElement("Rho_coord_grid");
        if (Radial_grid_element == nullptr) { std::cout << "Failed to parse the rho coord grid node!" << "\n"; return ERROR; }

        Grid_size = std::stoi(Radial_grid_element->Attribute("Grid_size"));
        Disk_params->Numerical_disk_params.R_coord_grid = std::make_shared<double[]>(Grid_size);
        Disk_params->Numerical_disk_params.R_coord_grid_size = Grid_size;

        for (size_t idx = 0; idx <= Grid_size - 1; idx++) {

            temp_param_var = Radial_grid_element->FirstChildElement(("Grid_point_idx_" + std::to_string(idx)).c_str());
            if (temp_param_var == nullptr) { std::cout << std::format("Failed to parse the r grid knot component at idx {}! \n", idx); return ERROR; }

            Disk_params->Numerical_disk_params.R_coord_grid[idx] = std::stod(temp_param_var->GetText());

        }

        // -------------------- The z coordinate grid 

        Z_coord_grid_element = Disk_data_element->FirstChildElement("Z_coord_grid");
        if (Z_coord_grid_element == nullptr) { std::cout << "Failed to parse the z coord grid node!" << "\n"; return ERROR; }

        Grid_size = std::stoi(Z_coord_grid_element->Attribute("Grid_size"));
        Disk_params->Numerical_disk_params.Z_coord_grid = std::make_shared<double[]>(Grid_size);
        Disk_params->Numerical_disk_params.Z_coord_grid_size = Grid_size;

        for (size_t idx = 0; idx <= Grid_size - 1; idx++) {

            temp_param_var = Z_coord_grid_element->FirstChildElement(("Grid_point_idx_" + std::to_string(idx)).c_str());
            if (temp_param_var == nullptr) { std::cout << std::format("Failed to parse the z grid knot component at idx {}! \n", idx); return ERROR; }

            Disk_params->Numerical_disk_params.Z_coord_grid[idx] = std::stod(temp_param_var->GetText());

        }

        return OK;

    case e_Colab_test_1:

        Disk_model_element = Accretion_disk_element->FirstChildElement("Colab_test_1_profile");
        if (Disk_model_element == nullptr) { std::cout << "Failed to find the colab_test_1 model element!" << "\n"; return ERROR; }

        // -------------------- The density scale
        temp_param_var = Disk_model_element->FirstChildElement("Density_scale_factor");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the colab_test_1 density scale!" << "\n"; return ERROR; }
        Disk_params->Colab_test_1_params.Density_scale = std::stod(temp_param_var->GetText());

        // --------------------  The density polytrope index
        temp_param_var = Disk_model_element->FirstChildElement("Radial_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the colab_test_1 radial scale!" << "\n"; return ERROR; }
        Disk_params->Colab_test_1_params.Radial_scale = std::stod(temp_param_var->GetText());

        // --------------------  The density data XML path
        temp_param_var = Disk_model_element->FirstChildElement("Vertical_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the colab_test_1 vertical scale!" << "\n"; return ERROR; }
        Disk_params->Colab_test_1_params.Vertical_scale = std::stod(temp_param_var->GetText());

        // -------------------- The disk Magnetic field geometry
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry enum!" << "\n"; return ERROR; }
        Mag_field_geometry_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Toroidal")) {

            Disk_params->Colab_test_1_params.Mag_field_params.e_Mag_field_geometry = Toroidal;

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Vertical")) {

            Disk_params->Colab_test_1_params.Mag_field_params.e_Mag_field_geometry = Vertical;

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Constant")) {

            Disk_params->Colab_test_1_params.Mag_field_params.e_Mag_field_geometry = Constant;

            // -------------------- The disk magnetic field geometry r component
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_r");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry r component!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_geometry[e_r - 1] = std::stod(temp_param_var->GetText());

            // -------------------- The disk magnetic field geometry theta component
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_theta");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry theta component!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_geometry[e_theta - 1] = std::stod(temp_param_var->GetText());

            // -------------------- The disk magnetic field geometry phi component 
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_phi");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry phi component!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_geometry[e_phi - 1] = std::stod(temp_param_var->GetText());

        }
        else { std::cout << "Unsupported magnetic field geometry type for the disk!" << "\n"; return ERROR; }

        // -------------------- The disk Magnetic field magnitude profile enum
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_magnitude_profile");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry enum!" << "\n"; return ERROR; }
        Mag_field_magnitude_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Power_law_based")) {

            /* ========== B(r) = B_0 * (r_0 / r)^n ========== */

            Disk_params->Colab_test_1_params.Mag_field_params.e_Mag_field_magnitude_profile = Power_law_based;

            // -------------------- The disk Magnetic field magnitude scale (B_0)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_magnitude_scale");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field scale!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_B_0 = std::stod(temp_param_var->GetText());

            // -------------------- The disk Magnetic field power (n)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_power");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field power law power!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_power = std::stod(temp_param_var->GetText());

            // -------------------- The disk Magnetic field radial scale (r_0)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_radial_scale");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field radial scale!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Mag_field_r_0 = std::stod(temp_param_var->GetText());

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Magnetization_based")) {

            Disk_params->Colab_test_1_params.Mag_field_params.e_Mag_field_magnitude_profile = Magnetization_based;

            // -------------------- The disk magnetization
            temp_param_var = Disk_model_element->FirstChildElement("Magnetization");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk Magnetization!" << "\n"; return ERROR; }
            Disk_params->Colab_test_1_params.Mag_field_params.Magnetization = std::stod(temp_param_var->GetText());

        }
        else { std::cout << "Unsupported magnetic field magnitude profile for the disk!" << "\n"; return ERROR; }

        return OK;

    default:

        Disk_model_element = Accretion_disk_element->FirstChildElement("Common_RAIF_profile");
        if (Disk_model_element == nullptr) { std::cout << "Failed to find the common RIAF disk model element!" << "\n"; return ERROR; }

        // -------------------- The disk electron density scale factor
        temp_param_var = Disk_model_element->FirstChildElement("Density_scale_factor");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk density scale factor!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Electron_density_scale = std::stod(temp_param_var->GetText());

        // -------------------- The disk electron temperature scale factor
        temp_param_var = Disk_model_element->FirstChildElement("Temperature_scale_factor");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk temperature scale factor!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Electron_temperature_scale = std::stod(temp_param_var->GetText());

        // -------------------- The disk Magnetic field geometry
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry enum!" << "\n"; return ERROR; }
        Mag_field_geometry_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Toroidal")) {

            Disk_params->Common_RIAF_params.Mag_field_params.e_Mag_field_geometry = Toroidal;

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Vertical")) {

            Disk_params->Common_RIAF_params.Mag_field_params.e_Mag_field_geometry = Vertical;

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_geometry_string.c_str()), "Constant")) {

            Disk_params->Common_RIAF_params.Mag_field_params.e_Mag_field_geometry = Constant;

            // -------------------- The disk magnetic field geometry r component
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_r");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry r component!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_geometry[e_r - 1] = std::stod(temp_param_var->GetText());

            // -------------------- The disk magnetic field geometry theta component
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_theta");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry theta component!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_geometry[e_theta - 1] = std::stod(temp_param_var->GetText());

            // -------------------- The disk magnetic field geometry phi component 
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_geometry_phi");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry phi component!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_geometry[e_phi - 1] = std::stod(temp_param_var->GetText());

        }
        else { std::cout << "Unsupported magnetic field geometry type for the disk!" << "\n"; return ERROR; }

        // -------------------- The disk Magnetic field magnitude profile enum
        temp_param_var = Disk_model_element->FirstChildElement("Mag_field_magnitude_profile");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field geometry enum!" << "\n"; return ERROR; }
        Mag_field_magnitude_string = temp_param_var->GetText();

        if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Power_law_based")) {

            /* ========== B(r) = B_0 * (r_0 / r)^n ========== */

            Disk_params->Common_RIAF_params.Mag_field_params.e_Mag_field_magnitude_profile = Power_law_based;

            // -------------------- The disk Magnetic field magnitude scale (B_0)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_magnitude_scale");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field scale!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_B_0 = std::stod(temp_param_var->GetText());

            // -------------------- The disk Magnetic field power (n)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_power");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field power law power!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_power = std::stod(temp_param_var->GetText());

            // -------------------- The disk Magnetic field radial scale (r_0)
            temp_param_var = Disk_model_element->FirstChildElement("Mag_field_radial_scale");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk magnetic field radial scale!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Mag_field_r_0 = std::stod(temp_param_var->GetText());

        }
        else if (0 == strcmp(static_cast<const char*>(Mag_field_magnitude_string.c_str()), "Magnetization_based")) {

            Disk_params->Common_RIAF_params.Mag_field_params.e_Mag_field_magnitude_profile = Magnetization_based;

            // -------------------- The disk magnetization
            temp_param_var = Disk_model_element->FirstChildElement("Magnetization");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the disk Magnetization!" << "\n"; return ERROR; }
            Disk_params->Common_RIAF_params.Mag_field_params.Magnetization = std::stod(temp_param_var->GetText());

        }
        else { std::cout << "Unsupported magnetic field magntide profile for the disk!" << "\n"; return ERROR; }

        // -------------------- The density radial power law
        temp_param_var = Disk_model_element->FirstChildElement("Density_power_law_power");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk density radial power law!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Density_power_law_power = std::stod(temp_param_var->GetText());

        // -------------------- The temperature radial power law
        temp_param_var = Disk_model_element->FirstChildElement("Temperature_power_law_power");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk temperature radial power law!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Temperature_power_law_power = std::stod(temp_param_var->GetText());

        // -------------------- The density radial cutoff scale
        temp_param_var = Disk_model_element->FirstChildElement("Density_cutoff_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk density radial cutoff scale!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Density_cutoff_scale = std::stod(temp_param_var->GetText());

        // -------------------- The temperature radial cutoff scale
        temp_param_var = Disk_model_element->FirstChildElement("Temperature_cutoff_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk temperature radial cutoff scale!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Temperature_cutoff_scale = std::stod(temp_param_var->GetText());

        // -------------------- The density r_cutoff
        temp_param_var = Disk_model_element->FirstChildElement("Density_cutoff_radius");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk density r_cutoff!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Density_cutoff_radius = std::stod(temp_param_var->GetText());

        // -------------------- The temperature r_cutoff
        temp_param_var = Disk_model_element->FirstChildElement("Temperature_cutoff_radius");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk temperature r_cutoff!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Temperature_cutoff_radius = std::stod(temp_param_var->GetText());

        // -------------------- The density r_0
        temp_param_var = Disk_model_element->FirstChildElement("Density_power_law_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk density power law scale!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Density_power_law_scale = std::stod(temp_param_var->GetText());

        // -------------------- The temperature r_0
        temp_param_var = Disk_model_element->FirstChildElement("Density_power_law_scale");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk temperature power law scale!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Temperature_power_law_scale = std::stod(temp_param_var->GetText());

        // -------------------- The disk opening angle
        temp_param_var = Disk_model_element->FirstChildElement("Opening_angle");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the common RIAF disk opening angle parameter!" << "\n"; return ERROR; }
        Disk_params->Common_RIAF_params.Disk_opening_angle = std::stod(temp_param_var->GetText());

        return OK;

    }

    return OK;

}

Return_Values static parse_geodesic_integrator_params(tinyxml2::XMLElement* Integrator_element, Integrator_parameters_type* Integrator_params) {

    tinyxml2::XMLElement* temp_param_var;

    // -------------------- Init stepsize
    temp_param_var = Integrator_element->FirstChildElement("init_stepsize");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the initial step size!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Init_stepzie = std::stod(temp_param_var->GetText());

    // -------------------- RK78 abs accuracy
    temp_param_var = Integrator_element->FirstChildElement("RK_abs_accuracy");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK78 abs accuracy parameter!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_abs_accuracy = std::stod(temp_param_var->GetText());

    // -------------------- RK78 rel accuracy
    temp_param_var = Integrator_element->FirstChildElement("RK_rel_accuracy");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK rel accuracy parameter!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_rel_accuracy = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 abs accuracy
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_abs_accuracy");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 abs accuracy parameter!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_abs_accuracy = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 rel accuracy
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_rel_accuracy");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 rel accuracy parameter!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_rel_accuracy = std::stod(temp_param_var->GetText());

    // -------------------- Step controller safety 1
    temp_param_var = Integrator_element->FirstChildElement("step_controller_safety_factor_1");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the step controller safety parameter 1!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Safety_1 = std::stod(temp_param_var->GetText());

    // -------------------- Step controller safety 2
    temp_param_var = Integrator_element->FirstChildElement("step_controller_safety_factor_2");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the step controller safety parameter 2!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Safety_2 = std::stod(temp_param_var->GetText());

    // -------------------- RK78 PID controller I gain
    temp_param_var = Integrator_element->FirstChildElement("RK_PID_controller_I_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK PID controller I gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_PID_gain_I = std::stod(temp_param_var->GetText());

    // -------------------- RK78 PID controller P gain
    temp_param_var = Integrator_element->FirstChildElement("RK_PID_controller_P_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK PID controller P gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_PID_gain_P = std::stod(temp_param_var->GetText());

    // -------------------- RK78 PID controller D gain
    temp_param_var = Integrator_element->FirstChildElement("RK_PID_controller_D_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK PID controller D gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_PID_gain_D = std::stod(temp_param_var->GetText());

    // -------------------- RK78 Gustafsson controller k_1 gain
    temp_param_var = Integrator_element->FirstChildElement("RK_Gustafsson_controller_k_1");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK Gustafsson controller k_1 gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_Gustafsson_k1 = std::stod(temp_param_var->GetText());

    // -------------------- RK78 Gustafsson controller k_2 gain
    temp_param_var = Integrator_element->FirstChildElement("RK_Gustafsson_controller_k_2");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the RK Gustafsson controller k_2 gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.RK_Gustafsson_k2 = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 PID controller I gain
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_PID_controller_I_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 PID controller I gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_PID_gain_I = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 PID controller P gain
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_PID_controller_P_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 PID controller P gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_PID_gain_P = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 PID controller D gain
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_PID_controller_D_gain");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 PID controller D gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_PID_gain_D = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 Gustafsson controller k_1 gain
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_Gustafsson_controller_k_1");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 Gustafsson controller k_1 gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_Gustafsson_k1 = std::stod(temp_param_var->GetText());

    // -------------------- ESDIRK54 Gustafsson controller k_2 gain
    temp_param_var = Integrator_element->FirstChildElement("ESDIRK54_Gustafsson_controller_k_2");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the ESDIRK54 Gustafsson controller k_2 gain!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.ESDIRK54_Gustafsson_k2 = std::stod(temp_param_var->GetText());

    // -------------------- Max relative step increase
    temp_param_var = Integrator_element->FirstChildElement("Max_rel_step_increase");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the max relative step increase!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Max_rel_step_increase = std::stod(temp_param_var->GetText());

    // -------------------- Min relative step increase
    temp_param_var = Integrator_element->FirstChildElement("Min_rel_step_increase");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the min relative step increase!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Min_rel_step_increase = std::stod(temp_param_var->GetText());

    // -------------------- Max integration count 
    temp_param_var = Integrator_element->FirstChildElement("max_integration_count");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the maximum integration count!" << "\n"; return ERROR; }
    Integrator_params->Max_integration_count = std::stoi(temp_param_var->GetText());

    // -------------------- Max affine parameter value
    temp_param_var = Integrator_element->FirstChildElement("max_affine_parameter");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the max affine parameter value!" << "\n"; return ERROR; }
    Integrator_params->Max_affine_param = std::stod(temp_param_var->GetText());

    // -------------------- Use adaptive step flag
    temp_param_var = Integrator_element->FirstChildElement("use_adaptive_step");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the use adaptive step flag!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Use_adaptive_step = std::stoi(temp_param_var->GetText());

    // -------------------- The step controller type
    temp_param_var = Integrator_element->FirstChildElement("Step_controller_type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the step controller type!" << "\n"; return ERROR; }
    std::string Step_controller_type = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Step_controller_type.c_str()), "Gustafsson")) {

        Integrator_params->Geodesic_Step_Controller_Params.Controller_type = Gustafsson;

    }
    else if (0 == strcmp(static_cast<const char*>(Step_controller_type.c_str()), "PID")) {

        Integrator_params->Geodesic_Step_Controller_Params.Controller_type = PID;

    }
    else {

        std::cout << "Unsupported step controller type!" << "\n";

        return ERROR;

    }

    // -------------------- Max upper stepsize
    temp_param_var = Integrator_element->FirstChildElement("max_upper_stepsize");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the max upper stepsize!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Max_upper_stepsize = std::stod(temp_param_var->GetText());

    // -------------------- Min upper stepsize
    temp_param_var = Integrator_element->FirstChildElement("min_upper_stepsize");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the min upper stepsize!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Min_upper_stepsize = std::stod(temp_param_var->GetText());

    if (Integrator_params->Geodesic_Step_Controller_Params.Min_upper_stepsize > Integrator_params->Geodesic_Step_Controller_Params.Max_upper_stepsize) {

        std::cout << "Min_upper_stepsize is larger than Max_upper_stepsize! Setting Min_upper_stepsize = 0.95 * Max_upper_stepsize.\n";

        Integrator_params->Geodesic_Step_Controller_Params.Min_upper_stepsize = 0.95 * Integrator_params->Geodesic_Step_Controller_Params.Max_upper_stepsize;

    }

    // -------------------- The max step in emission medium
    temp_param_var = Integrator_element->FirstChildElement("Max_step_in_emission_medium");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the max stepsize in the emission medium!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Max_step_inisde_emission_medium = std::stod(temp_param_var->GetText());

    // -------------------- The propagate optical depth flag
    temp_param_var = Integrator_element->FirstChildElement("Propagate_optical_depth");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the propagate optical depth flag!" << "\n"; return ERROR; }
    Integrator_params->Propagate_optical_depth = std::stod(temp_param_var->GetText());

    // -------------------- The max step b coefficient
    temp_param_var = Integrator_element->FirstChildElement("max_step_b_coeff");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the max stepsize b coefficient!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Max_step_b_coeff = std::stod(temp_param_var->GetText());

    // -------------------- The max step b coefficient
    temp_param_var = Integrator_element->FirstChildElement("dist_at_min_upper_stepsize");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the distance at min upper stepsize!" << "\n"; return ERROR; }
    Integrator_params->Geodesic_Step_Controller_Params.Dist_at_min_upper_stepsize = std::stod(temp_param_var->GetText());

    // -------------------- Default gegodesic integrator
    temp_param_var = Integrator_element->FirstChildElement("Integrator_type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the geodesic integrator type!" << "\n"; return ERROR; }
    std::string Default_geodesic_integrator_type = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Default_geodesic_integrator_type.c_str()), "RK78_Fehlberg")) {

        Integrator_params->e_Default_geodesic_integrator = RK78_Fehlberg;

    }
    else if (0 == strcmp(static_cast<const char*>(Default_geodesic_integrator_type.c_str()), "RK78_DP")) {

        Integrator_params->e_Default_geodesic_integrator = RK78_DP;

    }
    else if (0 == strcmp(static_cast<const char*>(Default_geodesic_integrator_type.c_str()), "ESDIRK54")) {

        Integrator_params->e_Default_geodesic_integrator = ESDIRK54;

    }
    else if (0 == strcmp(static_cast<const char*>(Default_geodesic_integrator_type.c_str()), "RK54")) {

        Integrator_params->e_Default_geodesic_integrator = RK54;

    }
    else {

        std::cout << "Unsupported geodesic integrator type!" << "\n";

        return ERROR;

    }

    return OK;

}

Return_Values static parse_emission_integrator_params(tinyxml2::XMLElement* Integrator_element, Integrator_parameters_type* Integrator_params) {

    tinyxml2::XMLElement* temp_param_var;

    // -------------------- Radiative transfer integrator
    temp_param_var = Integrator_element->FirstChildElement("Rad_Transfer_Integrator_type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the radiative transfer integrator type!" << "\n"; return ERROR; }
    std::string Radiative_transfer_integrator_type = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Radiative_transfer_integrator_type.c_str()), "RK54")) {

        Integrator_params->e_Radiative_transfer_integrator = RK54;
    
    }
    else if (0 == strcmp(static_cast<const char*>(Radiative_transfer_integrator_type.c_str()), "RK78_Fehlberg")) {

        Integrator_params->e_Radiative_transfer_integrator = RK78_Fehlberg;

    }
    else if (0 == strcmp(static_cast<const char*>(Radiative_transfer_integrator_type.c_str()), "RK78_DP")) {

        Integrator_params->e_Radiative_transfer_integrator = RK78_DP;

    }
    else if (0 == strcmp(static_cast<const char*>(Radiative_transfer_integrator_type.c_str()), "Analytic")) {

        Integrator_params->e_Radiative_transfer_integrator = Rad_Analytic;

    }
    else {

        std::cout << "Unsupported radiative transfer integrator type!" << "\n";

        return ERROR;

    }

    // -------------------- Parallel Transport
    temp_param_var = Integrator_element->FirstChildElement("Parallel_Transport_Integrator_type");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the radiative transfer integrator type!" << "\n"; return ERROR; }
    std::string Parallel_transport_integrator_type = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Parallel_transport_integrator_type.c_str()), "RK54")) {

        Integrator_params->e_Parallel_transport_integrator = RK54;

    }
    else if (0 == strcmp(static_cast<const char*>(Parallel_transport_integrator_type.c_str()), "RK78_Fehlberg")) {

        Integrator_params->e_Parallel_transport_integrator = RK78_Fehlberg;

    }
    else if (0 == strcmp(static_cast<const char*>(Parallel_transport_integrator_type.c_str()), "RK78_DP")) {

        Integrator_params->e_Parallel_transport_integrator = RK78_DP;

    }
    else {

        std::cout << "Unsupported parallel transport integrator type!" << "\n";

        return ERROR;

    }

    return OK;

}

Return_Values static parse_emission_model_params(tinyxml2::XMLElement* Emission_model_element, std::shared_ptr<Initial_conditions_type> p_Init_conditions) {

    tinyxml2::XMLElement* temp_param_var;

    if ((e_Kappa_ensamble == p_Init_conditions->Disk_params.Ensamble_type &&    0 != p_Init_conditions->Disk_params.Enable_flag) ||
         e_Kappa_ensamble == p_Init_conditions->Hotspot_params.Ensamble_type && 0 != p_Init_conditions->Hotspot_params.Electron_density_scale) {

        // -------------------- Kappa
        temp_param_var = Emission_model_element->FirstChildElement("Kappa");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the kappa value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Kappa = std::stod(temp_param_var->GetText());

    }

    if ((e_Debug_constant_functions == p_Init_conditions->Disk_params.Ensamble_type && 0 != p_Init_conditions->Disk_params.Enable_flag) ||
         e_Debug_constant_functions == p_Init_conditions->Hotspot_params.Ensamble_type && 0 != p_Init_conditions->Hotspot_params.Electron_density_scale) {

        // -------------------- Debug_j_I_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_j_I_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_j_I_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_j_I_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_j_Q_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_j_Q_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_j_Q_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_j_Q_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_j_U_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_j_U_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_j_U_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_j_U_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_j_V_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_j_V_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_j_V_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_j_V_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_alpha_I_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_alpha_I_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_alpha_I_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_alpha_I_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_alpha_Q_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_alpha_Q_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_alpha_Q_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_alpha_Q_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_alpha_U_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_alpha_U_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_alpha_U_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_alpha_U_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_alpha_V_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_alpha_V_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_alpha_V_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_alpha_V_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_rho_I_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_rho_I_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_rho_I_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_rho_I_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_rho_Q_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_rho_Q_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_rho_Q_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_rho_Q_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_rho_U_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_rho_U_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_rho_U_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_rho_U_value = std::stod(temp_param_var->GetText());

        // -------------------- Debug_rho_V_value
        temp_param_var = Emission_model_element->FirstChildElement("Debug_rho_V_value");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Debug_rho_V_value value!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Debug_rho_V_value = std::stod(temp_param_var->GetText());

    }

    if (e_Phenomenological_ensamble == p_Init_conditions->Disk_params.Ensamble_type ||
        e_Phenomenological_ensamble == p_Init_conditions->Hotspot_params.Ensamble_type) {


        // -------------------- Emission power law
        temp_param_var = Emission_model_element->FirstChildElement("Emission_power_law");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the phenomenological emission power law!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Phenomenological_emission_power_law = std::stod(temp_param_var->GetText());

        // -------------------- Source function power law
        temp_param_var = Emission_model_element->FirstChildElement("Source_f_power_law");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the phenomenological source function power law!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Phenomenological_source_f_power_law = std::stod(temp_param_var->GetText());

        // -------------------- Absorbtion coefficient
        temp_param_var = Emission_model_element->FirstChildElement("Absorbtion_coeff");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the phenomenological absorbtion coefficient!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Phenomenological_absorbtion_coeff = std::stod(temp_param_var->GetText());

        // -------------------- Emission coefficient
        temp_param_var = Emission_model_element->FirstChildElement("Emission_coeff");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the phenomenological emission coefficient!" << "\n"; return ERROR; }
        p_Init_conditions->Emission_params.Phenomenological_emission_coeff = std::stod(temp_param_var->GetText());

    }

    return OK;

}

Return_Values static parse_observer_parameters(tinyxml2::XMLElement* Observer_element, Observer_parameters_type* Observer_params) {

    tinyxml2::XMLElement* temp_param_var;

    // -------------------- Distance
    temp_param_var = Observer_element->FirstChildElement("Init_time");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observer init_time!" << "\n"; return ERROR; }
    Observer_params->init_time = std::stod(temp_param_var->GetText());

    // -------------------- Distance
    temp_param_var = Observer_element->FirstChildElement("Distance");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observer distance!" << "\n"; return ERROR; }
    Observer_params->distance = std::stod(temp_param_var->GetText());

    // -------------------- Inclination
    temp_param_var = Observer_element->FirstChildElement("Inclination");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observer inclination!" << "\n"; return ERROR; }
    Observer_params->inclination = std::stod(temp_param_var->GetText());

    // -------------------- Azimuth
    temp_param_var = Observer_element->FirstChildElement("Azimuth");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observer azimuth!" << "\n"; return ERROR; }
    Observer_params->azimuth = std::stod(temp_param_var->GetText());

    // -------------------- Camera Rotation Angle
    temp_param_var = Observer_element->FirstChildElement("Cam_rotation_angle");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the camera rotation angle!" << "\n"; return ERROR; }
    Observer_params->cam_rotation_angle = std::stod(temp_param_var->GetText());

    // -------------------- Image linear Y min
    temp_param_var = Observer_element->FirstChildElement("Image_y_min");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window linear Y min!" << "\n"; return ERROR; }
    Observer_params->y_min = std::stod(temp_param_var->GetText());

    // -------------------- Image linear Y max
    temp_param_var = Observer_element->FirstChildElement("Image_y_max");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window linear Y max!" << "\n"; return ERROR; }
    Observer_params->y_max = std::stod(temp_param_var->GetText());

    // -------------------- Image linear X min
    temp_param_var = Observer_element->FirstChildElement("Image_x_min");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window linear X min!" << "\n"; return ERROR; }
    Observer_params->x_min = std::stod(temp_param_var->GetText());

    // -------------------- Image linear X max
    temp_param_var = Observer_element->FirstChildElement("Image_x_max");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window linear X max!" << "\n"; return ERROR; }
    Observer_params->x_max = std::stod(temp_param_var->GetText());

    // -------------------- Image angular Y min
    temp_param_var = Observer_element->FirstChildElement("Image_y_angle_min");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window angular Y min!" << "\n"; return ERROR; }
    Observer_params->y_angle_min = std::stod(temp_param_var->GetText());

    // -------------------- Image angular Y max
    temp_param_var = Observer_element->FirstChildElement("Image_y_angle_max");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window angular Y max!" << "\n"; return ERROR; }
    Observer_params->y_angle_max = std::stod(temp_param_var->GetText());

    // -------------------- Image angular X min
    temp_param_var = Observer_element->FirstChildElement("Image_x_angle_min");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window angular X min!" << "\n"; return ERROR; }
    Observer_params->x_angle_min = std::stod(temp_param_var->GetText());

    // -------------------- Image angular X max
    temp_param_var = Observer_element->FirstChildElement("Image_x_angle_max");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse observation window angular X max!" << "\n"; return ERROR; }
    Observer_params->x_angle_max = std::stod(temp_param_var->GetText());

    // -------------------- Use angular coords flag
    temp_param_var = Observer_element->FirstChildElement("Use_angular_coords");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the \"use angular coords\" flag!" << "\n"; return ERROR; }
    Observer_params->Use_angular_coords = bool(std::stoi(temp_param_var->GetText()));

    // -------------------- Image resolution Y
    temp_param_var = Observer_element->FirstChildElement("Resolution_y");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse Y resolution!" << "\n"; return ERROR; }
    Observer_params->resolution_y = std::stoi(temp_param_var->GetText());

    // -------------------- Image resolution X
    temp_param_var = Observer_element->FirstChildElement("Resolution_x");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse X resolution!" << "\n"; return ERROR; }
    Observer_params->resolution_x = std::stoi(temp_param_var->GetText());

    // -------------------- Observation frequency
    temp_param_var = Observer_element->FirstChildElement("Obs_frequency");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the observation frequency!" << "\n"; return ERROR; }
    Observer_params->obs_frequency = std::stod(temp_param_var->GetText());

    // -------------------- Polarization flag
    temp_param_var = Observer_element->FirstChildElement("Include_polarization");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the polarization flag!" << "\n"; return ERROR; }
    Observer_params->include_polarization = std::stoi(temp_param_var->GetText());

    return OK;

}
Return_Values static parse_numerical_stellar_surface_csv(std::string CSV_path, Metric_parameters_type* Metric_params) {

    /* These exist to check weather the grid size actually got found and parsed from the csv. */
    std::optional<int> surface_grid_size;
    std::optional<double> mu_grid_min;
    std::optional<double> mu_grid_max;

    std::ifstream file(CSV_path);
    if (!file.is_open()) { throw std::runtime_error("Mjolnir ERROR: Could not open CSV file at path: " + CSV_path); }

    std::string line;
    while (std::getline(file, line)) {

        if (line.empty() || line[0] != '#') { break; }

        try {

            if (size_t pos_x = line.find("surface_grid_size = "); pos_x != std::string::npos) {

                surface_grid_size = std::stoi(line.substr(pos_x + sizeof("surface_grid_size = ") - 1));

            }
            else if (size_t pos_x_min = line.find("min_mu = "); pos_x_min != std::string::npos) {

                mu_grid_min = std::stod(line.substr(pos_x_min + sizeof("min_mu = ") - 1));

            }
            else if (size_t pos_x_max = line.find("max_mu = "); pos_x_max != std::string::npos) {

                mu_grid_max = std::stod(line.substr(pos_x_max + sizeof("max_mu = ") - 1));

            }
          
        }
        catch (const std::exception& error) {

            throw std::runtime_error("Failed to convert grid size in header: \"" + line + "\". Cause: " + error.what());

        }
    }
    file.close();

    /* This part is the actual validation that the above code found and parsed to integers the grid sizes. */
    if (!surface_grid_size.has_value() or !mu_grid_min.has_value() or !mu_grid_max.has_value()) {

        std::string missing_keys;

        if (!surface_grid_size.has_value()) missing_keys += "surface_grid_size ";
        if (!mu_grid_min.has_value()) missing_keys += "min_mu ";
        if (!mu_grid_max.has_value()) missing_keys += "max_mu ";

        throw std::runtime_error("Mjolnir ERROR: Could not parse the numerical grid size parameter: " + missing_keys);
    }

    Metric_params->Numerical_metric_params.Surface_grid_size = surface_grid_size.value();
    Metric_params->Numerical_metric_params.Surface_mu_max = mu_grid_max.value();
    Metric_params->Numerical_metric_params.Surface_mu_min = mu_grid_min.value();

    rapidcsv::Document CSV_reader(CSV_path,
                                  rapidcsv::LabelParams(0, -1),
                                  rapidcsv::SeparatorParams(','),
                                  rapidcsv::ConverterParams(),
                                  rapidcsv::LineReaderParams(true, '#'));

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_Surface_compactified_coord = new double[Metric_params->Numerical_metric_params.Surface_grid_size];

    auto x_parse_result = CSV_reader.GetColumn<double>("x");
    std::copy(x_parse_result.begin(), x_parse_result.end(), Metric_params->Numerical_metric_params.Raw_Surface_compactified_coord);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_Surface_mu_coord = new double[Metric_params->Numerical_metric_params.Surface_grid_size];

    auto mu_parse_result = CSV_reader.GetColumn<double>("mu");
    std::copy(mu_parse_result.begin(), mu_parse_result.end(), Metric_params->Numerical_metric_params.Raw_Surface_mu_coord);

    // ----------------------------------------------------------------------- 

    return OK;

}

Return_Values static parse_numerical_metric_csv(std::string CSV_path, Metric_parameters_type* Metric_params) {

    /* These exist to check weather the grid size actually got found and parsed from the csv. */
    std::optional<double> Star_radius;

    std::optional<int> Radial_grid_size;
    std::optional<double> Radial_grid_min;
    std::optional<double> Radial_grid_max;

    std::optional<int> Theta_grid_size;
    std::optional<double> Theta_grid_min;
    std::optional<double> Theta_grid_max;

    std::ifstream file(CSV_path);
    if (!file.is_open()) { throw std::runtime_error("Mjolnir ERROR: Could not open CSV file at path: " + CSV_path); }

    std::string line;
    while (std::getline(file, line)) {

        if (line.empty() || line[0] != '#') { break; }

        try {

            if (size_t pos_r_star = line.find("r_star = "); pos_r_star != std::string::npos) {

                Star_radius = std::stod(line.substr(pos_r_star + sizeof("r_star = ") - 1));

            }
            else if (size_t pos_x = line.find("x_grid_size = "); pos_x != std::string::npos) {

                Radial_grid_size = std::stoi(line.substr(pos_x + sizeof("x_grid_size = ") - 1));

            }
            else if (size_t pos_x_min = line.find("min_x = "); pos_x_min != std::string::npos) {

                Radial_grid_min = std::stod(line.substr(pos_x_min + sizeof("min_x = ") - 1));

            }
            else if (size_t pos_x_max = line.find("max_x = "); pos_x_max != std::string::npos) {

                Radial_grid_max = std::stod(line.substr(pos_x_max + sizeof("max_x = ") - 1));

            }
            else if (size_t pos_theta = line.find("theta_grid_size = "); pos_theta != std::string::npos) {

                Theta_grid_size = std::stoi(line.substr(pos_theta + sizeof("theta_grid_size = ") - 1));

            }
            else if (size_t pos_theta_min = line.find("min_theta = "); pos_theta_min != std::string::npos) {

                Theta_grid_min = std::stod(line.substr(pos_theta_min + sizeof("min_theta = ") - 1));

            }
            else if (size_t pos_theta_max = line.find("max_theta = "); pos_theta_max != std::string::npos) {

                Theta_grid_max = std::stod(line.substr(pos_theta_max + sizeof("max_theta = ") - 1));

            }
        }
        catch (const std::exception& error) {

            throw std::runtime_error("Failed to convert grid size in header: \"" + line + "\". Cause: " + error.what());

        }
    }
    file.close();

    /* This part is the actual validation that the above code found and parsed to integers the grid sizes. */
    if (!Radial_grid_size.has_value() or !Theta_grid_size.has_value() or
        !Radial_grid_min.has_value() or !Radial_grid_max.has_value() or
        !Theta_grid_min.has_value() or !Theta_grid_max.has_value() or
        (!Star_radius.has_value() and Metric_params->Numerical_metric_params.e_Compactificaton_type == Compactification_scheme_enums::e_NS_scheme)) {

        std::string missing_keys;

        if (Metric_params->Numerical_metric_params.e_Compactificaton_type == Compactification_scheme_enums::e_NS_scheme) {

            if (!Star_radius.has_value()) missing_keys += "r_star ";

        }

        if (!Radial_grid_size.has_value()) missing_keys += "x_grid_size ";
        if (!Theta_grid_size.has_value()) missing_keys += "theta_grid_size ";
        if (!Theta_grid_min.has_value()) missing_keys += "min_theta ";
        if (!Theta_grid_max.has_value()) missing_keys += "max_theta ";
        if (!Radial_grid_max.has_value()) missing_keys += "max_x ";
        if (!Radial_grid_min.has_value()) missing_keys += "min_x ";

        throw std::runtime_error("Mjolnir ERROR: Could not parse the numerical grid size parameter: " + missing_keys);
    }

    if (Metric_params->Numerical_metric_params.e_Compactificaton_type == Compactification_scheme_enums::e_NS_scheme) {

        Metric_params->Numerical_metric_params.Star_radius = Star_radius.value();

    }

    Metric_params->Numerical_metric_params.Radial_grid_size = Radial_grid_size.value();
    Metric_params->Numerical_metric_params.Radial_grid_max = Radial_grid_max.value();
    Metric_params->Numerical_metric_params.Radial_grid_min = Radial_grid_min.value();

    Metric_params->Numerical_metric_params.Theta_grid_size = Theta_grid_size.value();
    Metric_params->Numerical_metric_params.Theta_grid_max = Theta_grid_max.value();
    Metric_params->Numerical_metric_params.Theta_grid_min = Theta_grid_min.value();

    rapidcsv::Document CSV_reader(CSV_path,
                                  rapidcsv::LabelParams(0, -1),
                                  rapidcsv::SeparatorParams(','),
                                  rapidcsv::ConverterParams(),
                                  rapidcsv::LineReaderParams(true, '#'));

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_F_0_data = new double[Metric_params->Numerical_metric_params.Radial_grid_size * 
                                                                     Metric_params->Numerical_metric_params.Theta_grid_size];

    auto F_0_parse_result = CSV_reader.GetColumn<double>("F_0");
    std::copy(F_0_parse_result.begin(), F_0_parse_result.end(), Metric_params->Numerical_metric_params.Raw_F_0_data);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_F_1_data = new double[Metric_params->Numerical_metric_params.Radial_grid_size *
                                                                     Metric_params->Numerical_metric_params.Theta_grid_size];

    auto F_1_parse_result = CSV_reader.GetColumn<double>("F_1");
    std::copy(F_1_parse_result.begin(), F_1_parse_result.end(), Metric_params->Numerical_metric_params.Raw_F_1_data);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_F_2_data = new double[Metric_params->Numerical_metric_params.Radial_grid_size *
                                                                     Metric_params->Numerical_metric_params.Theta_grid_size];

    auto F_2_parse_result = CSV_reader.GetColumn<double>("F_2");
    std::copy(F_2_parse_result.begin(), F_2_parse_result.end(), Metric_params->Numerical_metric_params.Raw_F_2_data);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Raw_W_data = new double[Metric_params->Numerical_metric_params.Radial_grid_size *
                                                                   Metric_params->Numerical_metric_params.Theta_grid_size];

    auto W_parse_result = CSV_reader.GetColumn<double>("W");
    std::copy(W_parse_result.begin(), W_parse_result.end(), Metric_params->Numerical_metric_params.Raw_W_data);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Compactified_radial_grid = new double[Metric_params->Numerical_metric_params.Radial_grid_size];

    auto x_parse_result = CSV_reader.GetColumn<double>("x");
    std::copy(x_parse_result.begin(), 
              x_parse_result.begin() + Metric_params->Numerical_metric_params.Radial_grid_size, 
              Metric_params->Numerical_metric_params.Compactified_radial_grid);

    // ----------------------------------------------------------------------- 

    Metric_params->Numerical_metric_params.Theta_grid = new double[Metric_params->Numerical_metric_params.Theta_grid_size];

    auto theta_parse_result = CSV_reader.GetColumn<double>("theta");

    for (int idx = 0; idx < Metric_params->Numerical_metric_params.Theta_grid_size; idx++) {

        Metric_params->Numerical_metric_params.Theta_grid[idx] = theta_parse_result[idx * Metric_params->Numerical_metric_params.Radial_grid_size];

    }

    return OK;

}

Return_Values static parse_metric_parameters(tinyxml2::XMLElement* Metric_element, Metric_parameters_type* Metric_params) {

    tinyxml2::XMLElement* temp_param_var;

    std::string Metric_type = Metric_element->FirstChildElement("Metric_type")->GetText();

    if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Kerr")) {

        Metric_params->e_Spacetime = Kerr;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("Spin_parameter");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric spin parameter!" << "\n"; return ERROR; }
        Metric_params->Spin = std::stod(temp_param_var->GetText());

    }
    else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Wormhole")) {

        Metric_params->e_Spacetime = Wormhole;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("Spin_parameter");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric spin parameter!" << "\n"; return ERROR; }
        Metric_params->Spin = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("WH_redshift");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the wormhole redshift parameter!" << "\n"; return ERROR; }
        Metric_params->Redshift_Parameter = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("WH_r_throat");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the wormhole throat radius!" << "\n"; return ERROR; }
        Metric_params->R_throat = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("WH_stop_at_throat");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the wormhole \"stop at the throat\" flag!" << "\n"; return ERROR; }
        Metric_params->Stop_At_Throat = std::stoi(temp_param_var->GetText());

    }
    else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Janis-Newman-Winicour")) {

        Metric_params->e_Spacetime = Janis_Newman_Winicour;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("JNW_gamma");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Janis-Newman-Winicour metric parameter!" << "\n"; return ERROR; }
        Metric_params->JNW_Gamma_Parameter = std::stod(temp_param_var->GetText());

    }
    else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Einstein-Gauss-Bonnet")) {

        Metric_params->e_Spacetime = Einstein_Gauss_Bonnet;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("EGB_gamma");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the Einstein-Gauss-Bonnet metric parameter!" << "\n"; return ERROR; }
        Metric_params->GB_Gamma_Parameter = std::stod(temp_param_var->GetText());

    }
    else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Regular-Black-Hole")) {

        Metric_params->e_Spacetime = Reg_Black_Hole;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("RBH_param");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the regular black hole metric parameter!" << "\n"; return ERROR; }
        Metric_params->RBH_Parameter = std::stod(temp_param_var->GetText());

    }
    else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Black-Hole-w-Dark-Matter")) {

        Metric_params->e_Spacetime = BH_w_Dark_Matter;

        temp_param_var = Metric_element->FirstChildElement("Mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the metric mass parameter!" << "\n"; return ERROR; }
        Metric_params->Mass = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("Halo_compactness");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the dark matter halo compactness!" << "\n"; return ERROR; }
        Metric_params->Compactness = std::stod(temp_param_var->GetText());

        temp_param_var = Metric_element->FirstChildElement("Halo_mass");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the dark matter halo mass!" << "\n"; return ERROR; }
        Metric_params->Halo_Mass = std::stod(temp_param_var->GetText());

    }else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Numerical")) {

        Metric_params->e_Spacetime = Numerical;

        temp_param_var = Metric_element->FirstChildElement("Numerical_metric_spline_path");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical metric csv file path!" << "\n"; return ERROR; }
        Metric_params->Numerical_metric_params.Metric_file_path = temp_param_var->GetText();


        std::string Compactification_type = Metric_element->FirstChildElement("Numerical_metric_compactification_type")->GetText();

        if (0 == strcmp(static_cast<const char*>(Compactification_type.c_str()), "BH_Scheme")) {

            Metric_params->Numerical_metric_params.e_Compactificaton_type = e_BH_scheme;

        }
        else if (0 == strcmp(static_cast<const char*>(Compactification_type.c_str()), "NS_Scheme")) {

            Metric_params->Numerical_metric_params.e_Compactificaton_type = e_NS_scheme;

            temp_param_var = Metric_element->FirstChildElement("Numerical_stellar_surface_path");
            if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical stellar surface csv file path!" << "\n"; return ERROR; }
            Metric_params->Numerical_metric_params.Stellar_surface_file_path = temp_param_var->GetText();


        }
        else {

            std::cout << "Mjolnir ERROR: Unsupported compactification type!\n";
            return ERROR;

        }

        if (OK != parse_numerical_metric_csv(Metric_params->Numerical_metric_params.Metric_file_path, Metric_params)) { std::cout << "Failed to parse the metric csv!" << "\n"; return ERROR; }

        if (Compactification_scheme_enums::e_NS_scheme == Metric_params->Numerical_metric_params.e_Compactificaton_type) {

            if (OK != parse_numerical_stellar_surface_csv(Metric_params->Numerical_metric_params.Stellar_surface_file_path, Metric_params)) { std::cout << "Failed to parse the stellar surface csv!" << "\n"; return ERROR; }

        }

        temp_param_var = Metric_element->FirstChildElement("Horizon_radius");
        if (temp_param_var == nullptr) { std::cout << "Failed to parse the numerical horizon radius!" << "\n"; return ERROR; }
        Metric_params->Numerical_metric_params.Horizon_radius = std::stod(temp_param_var->GetText());

        std::string Anzatz_type = Metric_element->FirstChildElement("Numerical_metric_anzatz_type")->GetText();

        if (0 == strcmp(static_cast<const char*>(Anzatz_type.c_str()), "Anzatz_1")) {

            Metric_params->Numerical_metric_params.e_Anzatz = e_Anzatz_1;

        }
        else if (0 == strcmp(static_cast<const char*>(Anzatz_type.c_str()), "Anzatz_2")) {

            Metric_params->Numerical_metric_params.e_Anzatz = e_Anzatz_2;

        }
        else { std::cout << "Unsuppored metric anzatz type! \n"; return ERROR; }

        std::string Spline_type = Metric_element->FirstChildElement("Numerical_metric_spline_type")->GetText();

        if (0 == strcmp(static_cast<const char*>(Spline_type.c_str()), "Custom_cubic")) {

            Metric_params->Numerical_metric_params.e_Spline_type = Custom_cubic;

        }
        else if (0 == strcmp(static_cast<const char*>(Spline_type.c_str()), "GSL_cubic")) {

            Metric_params->Numerical_metric_params.e_Spline_type = GSL_cubic;

        }
        else if (0 == strcmp(static_cast<const char*>(Spline_type.c_str()), "GSL_linear")) {

            Metric_params->Numerical_metric_params.e_Spline_type = GSL_linear;
        }
        else { std::cout << "Unsuppored metric spline type! \n"; return ERROR; }

    }else if (0 == strcmp(static_cast<const char*>(Metric_type.c_str()), "Minkowski")) {

        Metric_params->e_Spacetime = Minkowski;

    }
    else { std::cout << "Unsupported metric type! \n"; return ERROR; }

    temp_param_var = Metric_element->FirstChildElement("Scattering_radius");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the scattering radius!" << "\n"; return ERROR; }
    Metric_params->Scattering_radius = std::stod(temp_param_var->GetText());

    temp_param_var = Metric_element->FirstChildElement("Distance_to_singular_point");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the distance to the singular point!" << "\n"; return ERROR; }
    Metric_params->Min_distance_to_singular_point = std::stod(temp_param_var->GetText());

    return OK;

}


Return_Values static parse_file_manager_params(tinyxml2::XMLElement* File_manager_element, File_manager_parameters* File_manager_params) {

    tinyxml2::XMLElement* temp_param_var;

    // -------------------- Sim mode 2 input file path
    temp_param_var = File_manager_element->FirstChildElement("Sim_mode_1_input_file_path");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the simulation mode 2 input file path!" << "\n"; return ERROR; }
    if (temp_param_var->GetText() != nullptr) { File_manager_params->Sim_mode_1_imput_path = temp_param_var->GetText(); }

    // -------------------- Output file path
    temp_param_var = File_manager_element->FirstChildElement("Output_file_directory");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the output file directory!" << "\n"; return ERROR; }
    File_manager_params->Output_file_directory = temp_param_var->GetText();

    // -------------------- Common file names
    temp_param_var = File_manager_element->FirstChildElement("Common_file_names");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the common output file name!" << "\n"; return ERROR; }
    if (temp_param_var->GetText() != nullptr) { File_manager_params->Common_file_names = temp_param_var->GetText(); }

    // -------------------- Vertex shader path
    temp_param_var = File_manager_element->FirstChildElement("Vert_shader_path");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the vertex shader path!" << "\n"; return ERROR; }
    File_manager_params->Vert_shader_path = temp_param_var->GetText();

    // -------------------- Fragment shader path
    temp_param_var = File_manager_element->FirstChildElement("Frag_shader_path");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the fragment shader path!" << "\n"; return ERROR; }
    File_manager_params->Frag_shader_path = temp_param_var->GetText();

    // -------------------- Truncate files flag
    temp_param_var = File_manager_element->FirstChildElement("Truncate_files");
    if (temp_param_var == nullptr) { std::cout << "Failed to parse the Truncate Files flag!" << "\n"; return ERROR; }
    File_manager_params->Truncate_files = std::stoi(temp_param_var->GetText());

    return OK;

}

Return_Values parse_simulation_input_XML(const std::string input_file_path, std::shared_ptr<Initial_conditions_type> const p_Initial_conditions) {

    tinyxml2::XMLDocument xml_doc;

    tinyxml2::XMLError e_parse_result = xml_doc.LoadFile(static_cast<const char*>(input_file_path.c_str()));
    if (e_parse_result != tinyxml2::XML_SUCCESS) { std::cout << "Failed to find the input XML!" << "\n"; return ERROR; }

    tinyxml2::XMLElement* Root_node = xml_doc.FirstChildElement("Simulation_Input");
    if (Root_node == nullptr) { return ERROR; }

    p_Initial_conditions->File_manager_params.Simulation_name = Root_node->Attribute("Simulation_Name");

    tinyxml2::XMLElement* temp_param_var;

    /* ====================================== Parse the average pitch angle flag and sample number ====================================== */

    temp_param_var = Root_node->FirstChildElement("Average_emission_pitch_angle");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the pitch angle averaging flag!" << "\n"; return ERROR; }
    p_Initial_conditions->Average_electron_pitch_angle = std::stoi(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Emission_pitch_angle_samples_to_average");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the number of pitch angle samples to average!" << "\n"; return ERROR; }
    p_Initial_conditions->Emission_pitch_angle_samples_to_average = std::stoi(temp_param_var->GetText());

    /* ====================================== Parse the simulation mode specific settings ====================================== */

    temp_param_var = Root_node->FirstChildElement("Simulation_mode");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the simulation mode!" << "\n"; return ERROR; }
    p_Initial_conditions->Simulation_mode = static_cast<Simulation_mode_enums>(std::stoi(temp_param_var->GetText()));

    temp_param_var = Root_node->FirstChildElement("Sim_mode_1_param_value_number");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the simulation mode 2 number of metric parameter values!" << "\n"; return ERROR; }
    p_Initial_conditions->Sim_mode_1_param_value_number = std::stoi(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Sim_mode_2_X_init");
    if (temp_param_var == nullptr) { std::cout << "Failed to find sim mode 3 X init!" << "\n"; return ERROR; }
    p_Initial_conditions->Sim_mode_2_X_init = std::stod(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Sim_mode_2_Y_init");
    if (temp_param_var == nullptr) { std::cout << "Failed to find sim mode 3 Y init!" << "\n"; return ERROR; }
    p_Initial_conditions->Sim_mode_2_Y_init = std::stod(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Min_image_order");
    if (temp_param_var == nullptr) { std::cout << "Failed to find min image order!" << "\n"; return ERROR; }
    p_Initial_conditions->Min_order = std::stoi(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Max_image_order");
    if (temp_param_var == nullptr) { std::cout << "Failed to find max image order!" << "\n"; return ERROR; }
    p_Initial_conditions->Max_order = std::stoi(temp_param_var->GetText());

    temp_param_var = Root_node->FirstChildElement("Order_counting_scheme");
    if (temp_param_var == nullptr) { std::cout << "Failed to find order cocunting scheme!" << "\n"; return ERROR; }

    std::string Order_counting_scheme = temp_param_var->GetText();

    if (0 == strcmp(static_cast<const char*>(Order_counting_scheme.c_str()), "Turning point based")) {

        p_Initial_conditions->e_Order_counting_scheme = e_Turning_point_based;

    }
    else if (0 == strcmp(static_cast<const char*>(Order_counting_scheme.c_str()), "Equatorial crossing based")) {

        p_Initial_conditions->e_Order_counting_scheme = e_Equatorial_crossing_based;

    }
    else { std::cout << "Unsuppored image order counging scheme! \n"; return ERROR; }
    

    /* ====================================== Parse the central object mass ====================================== */

    temp_param_var = Root_node->FirstChildElement("Central_object_mass");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the central object mass!" << "\n"; return ERROR; }
    p_Initial_conditions->central_object_mass = std::stod(temp_param_var->GetText());

    /* ====================================== Parse the observer parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Observer");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the Observer node!" << "\n"; return ERROR; }
    if (OK != parse_observer_parameters(temp_param_var, &p_Initial_conditions->Observer_params)) { return ERROR; }

    /* ====================================== Parse the metric parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Metric");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the Metric node!" << "\n"; return ERROR; }
    if (OK != parse_metric_parameters(temp_param_var, &p_Initial_conditions->Metric_parameters)) { return ERROR; };

    /* ====================================== Parse the geodesic integrator parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Geodesic_Integrator");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the geodesic integrator node!" << "\n"; return ERROR; }
    if (OK != parse_geodesic_integrator_params(temp_param_var, &p_Initial_conditions->Integrator_params)) { return ERROR; };

    p_Initial_conditions->Integrator_params.Geodesic_Step_Controller_Params.Dist_to_Observer = p_Initial_conditions->Observer_params.distance;

    /* ====================================== Parse the rad transfer integrator parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Emission_Integrator");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the emission integrator node!" << "\n"; return ERROR; }
    if (OK != parse_emission_integrator_params(temp_param_var, &p_Initial_conditions->Integrator_params)) { return ERROR; };

    /* ====================================== Parse the accretion disk parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Accretion_Disk");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the Accretion Disk node!" << "\n"; return ERROR; }
    if (OK != parse_disk_params(temp_param_var, &p_Initial_conditions->Disk_params)) { return ERROR; };

    if (p_Initial_conditions->Disk_params.e_Disk_model == e_Numerical) {

        p_Initial_conditions->Disk_params.Max_disk_density *= Constants::conversions::density_geom_to_cgs / pow(p_Initial_conditions->central_object_mass, 2) / Constants::cgs::m_proton;

    }

    /* ====================================== Parse the hotspot parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Hotspot");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the Hotspot node!" << "\n"; return ERROR; }
    if (OK != parse_hotspot_params(temp_param_var, &p_Initial_conditions->Hotspot_params)) { return ERROR; };

    /* ====================================== Parse the emission model parameters ====================================== */

    temp_param_var = Root_node->FirstChildElement("Emission_models");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the Hotspot node!" << "\n"; return ERROR; }
    if (OK != parse_emission_model_params(temp_param_var, p_Initial_conditions)) { return ERROR; };

    /* ====================================== Parse the file paths ====================================== */

    temp_param_var = Root_node->FirstChildElement("File_Manager");
    if (temp_param_var == nullptr) { std::cout << "Failed to find the File paths node!" << "\n"; return ERROR; }
    if (OK != parse_file_manager_params(temp_param_var, &p_Initial_conditions->File_manager_params)) { return ERROR; };

    return OK;

}