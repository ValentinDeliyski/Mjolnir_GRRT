#include "General_math_functions.h"

double vector_norm(const double* const Vector, const int Vector_size) {

	double norm{};

	for (int index = 0; index < Vector_size ; index++) {

		norm += Vector[index] * Vector[index];

	}
	
	return std::sqrt(norm);

};

void matrix_matrix_multiply(const double Mat_A[4][4], const double Mat_B[4][4], double Result[4][4]) {

	/* Note to self: This memset is here for a reason, so do not remove it! */
	memset(Result, 0, 16 * sizeof(double));

	for (int row = 0; row < 4; row++) {

		for (int column = 0; column < 4; column++){

			Result[row][column] = 0.0;

			for (int k = 0; k < 4; k++) {

				Result[row][column] += Mat_A[row][k] * Mat_B[k][column];

			}
		}
	}
}

void mat_vec_multiply_4D(double const Matrix[4][4], const double* const Vector, double* const Result) {

	/* Note to self: This memset is here for a reason, so do not remove it! */
	memset(Result, 0, 4 * sizeof(double));

	for (int row = 0; row < 4; row++) {

		for (int column = 0; column < 4; column++) {

			Result[row] += Matrix[row][column] * Vector[column];

		}
	}

}

double get_max_element(const double* const Vector, int const Element_number) {

	double max = fabs(Vector[0]);
	double max_candidate = 0;

	for (int index = 1; index < Element_number; index++) {

		max_candidate = fabs(Vector[index]);

		if (max_candidate > max) {
			
			max = max_candidate;
		
		}

	}

	return max;
}

double get_max_relative_error(const double* const Error_state, const double* const Current_state) {

	double max_rel_error = fabs(Error_state[e_t] / Current_state[e_t]);

	if (isinf(max_rel_error) or isnan(max_rel_error)) { max_rel_error = 0.0; }

	for (int index = e_r; index < e_Dynamic_state_size; index += 1) {

		double temp_error = fabs(Error_state[index] / (Current_state[index]));

		if (temp_error > max_rel_error and !isinf(temp_error)) {

			max_rel_error = temp_error;

		}
	}

	return max_rel_error;
}

void get_cubic_polynomial_roots(const double a_coeff, const double b_coeff, const double c_coeff, const double d_coeff, std::complex<double>* const roots) {

	const std::complex<double> p_coeff = (3 * a_coeff * c_coeff - pow(b_coeff, 2)) / (3 * pow(a_coeff, 2));
	const std::complex<double> q_coeff = (2 * pow(b_coeff, 3) - 9 * a_coeff * b_coeff * c_coeff + 27 * pow(a_coeff, 2) * d_coeff) / (27 * pow(a_coeff, 3));

	roots[0] = 2. * sqrt(-p_coeff / 3.) * cos(1. / 3 * acos(3. * q_coeff / (2. * p_coeff) * sqrt(-3. / p_coeff))) - b_coeff / (3. * a_coeff);
	roots[1] = 2. * sqrt(-p_coeff / 3.) * cos(1. / 3 * acos(3. * q_coeff / (2. * p_coeff) * sqrt(-3. / p_coeff)) - 2. * std::numbers::pi / .3) - b_coeff / (3. * a_coeff);
	roots[2] = 2. * sqrt(-p_coeff / 3.) * cos(1. / 3 * acos(3. * q_coeff / (2. * p_coeff) * sqrt(-3. / p_coeff)) - 4. * std::numbers::pi / .3) - b_coeff / (3. * a_coeff);

}

double dot_product(const double* const Vector_1, const double* const Vector_2, int Vector_size) {

	double result{};

	for (int index = 0; index < Vector_size; index++) {

		result += Vector_1[index] * Vector_2[index];

	}

	return result;

}

void cross_product(const double* const Vec_1, const double* const Vec_2, double* const Result) {

	Result[e_x] = Vec_1[e_y] * Vec_2[e_z] - Vec_1[e_z] * Vec_2[e_y];
	Result[e_y] = Vec_1[e_z] * Vec_2[e_x] - Vec_1[e_x] * Vec_2[e_z];
	Result[e_z] = Vec_1[e_x] * Vec_2[e_y] - Vec_1[e_y] * Vec_2[e_x];

}

void convert_spherical_to_cartesian(const double* const Spherical_Coords, double* const Cartesian_Coords) {

	double sin_theta = sin(Spherical_Coords[e_theta]);
	double cos_theta = cos(Spherical_Coords[e_theta]);

	double sin_phi = sin(Spherical_Coords[e_phi]);
	double cos_phi = cos(Spherical_Coords[e_phi]);

	Cartesian_Coords[e_x] = Spherical_Coords[e_r] * sin_theta * cos_phi;
	Cartesian_Coords[e_y] = Spherical_Coords[e_r] * sin_theta * sin_phi;
	Cartesian_Coords[e_z] = Spherical_Coords[e_r] * cos_theta;

}

void convert_cartesian_to_spherical(const double* const Cartesian_Coords, double* const Spherical_Coords) {

	Spherical_Coords[e_r]  = Cartesian_Coords[e_x] * Cartesian_Coords[e_x];
	Spherical_Coords[e_r] += Cartesian_Coords[e_y] * Cartesian_Coords[e_y];
	Spherical_Coords[e_r] += Cartesian_Coords[e_z] * Cartesian_Coords[e_z];
	Spherical_Coords[e_r]  = sqrt(Spherical_Coords[e_r]);

	Spherical_Coords[e_theta] = acos(Cartesian_Coords[e_z] / Spherical_Coords[e_r]);

	Spherical_Coords[e_phi] = atan2(Cartesian_Coords[e_y], Cartesian_Coords[e_x]);

}

void add_vectors(const double* const Vec_1, const double* const Vec_2, const int size, double* const Result) {

	for (int idx = 0; idx < size; idx++) {

		Result[idx] = Vec_1[idx] + Vec_2[idx];

	}

}