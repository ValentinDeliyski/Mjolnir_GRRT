#pragma once
#include "Enumerations.h"

/* This string is in its own file because all emission models use it and need to include it. */

struct Phenomenological_mag_field_params_type {

	/*! @brief Specifies the direction of the magnetic field. */
	Magnetic_field_geometry_enums e_Mag_field_geometry{};

	/*! @brief Specifies how the magnitude of the magnetic field is calculated. */
	Magnetic_field_magnitude_enums e_Mag_field_magnitude_profile{};

	/*! @brief The disk magnetization value [-]. */
	double Magnetization{};

	/*! @brief The constant magnetic field geometry in the Eularian frame.
	   The components are specified as [B_r, B_theta, B_phi].
	   This vector gets normalized with the metric before use. */
	double Mag_field_geometry[3]{};

	double Mag_field_B_0{};

	double Mag_field_power{};

	double Mag_field_r_0{};

};