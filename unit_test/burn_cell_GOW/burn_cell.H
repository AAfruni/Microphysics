#ifndef BURN_CELL_H
#define BURN_CELL_H

#include <fstream>
#include <iostream>

#include <burner.H>
#include <eos.H>
#include <extern_parameters.H>
#include <fundamental_constants.H>
#include <network.H>
#include <actual_network.H>

amrex::Real grav_constant = 6.674e-8;

AMREX_INLINE
auto burn_cell_c() -> int {

  burn_t state;

  amrex::Real numdens[NumSpec] = {-1.0};
  int n;
  int x;
  int nn;

  amrex::Real metal = network_rp::metallicity;

  for (n = 1; n <= NumSpec; ++n) {
    switch (n) {

    case 1:
      numdens[n - 1] = unit_test_rp::primary_species_1;
      break;
    case 2:
      numdens[n - 1] = unit_test_rp::primary_species_2;
      break;
    case 3:
      numdens[n - 1] = unit_test_rp::primary_species_3;
      break;
    case 4:
      numdens[n - 1] = unit_test_rp::primary_species_4;
      break;
    case 5:
      numdens[n - 1] = unit_test_rp::primary_species_5;
      break;
    case 6:
      numdens[n - 1] = unit_test_rp::primary_species_6;
      break;
    case 7:
      numdens[n - 1] = unit_test_rp::primary_species_7;
      break;
    case 8:
      numdens[n - 1] = unit_test_rp::primary_species_8;
      break;
    case 9:
      numdens[n - 1] = unit_test_rp::primary_species_9*metal;
      break;
    case 10:
      numdens[n - 1] = unit_test_rp::primary_species_10;
      break;
    case 11:
      numdens[n - 1] = unit_test_rp::primary_species_11;
      break;
    case 12:
      numdens[n - 1] = unit_test_rp::primary_species_12*metal;
      break;
    case 13:
      numdens[n - 1] = unit_test_rp::primary_species_13*metal;
      break;
    case 14:
      numdens[n - 1] = unit_test_rp::primary_species_14;
      break;
    case 15:
      numdens[n - 1] = unit_test_rp::primary_species_15;
      break;
    case 16:
      numdens[n - 1] = unit_test_rp::primary_species_16;
      break;
    case 17:
      numdens[n - 1] = unit_test_rp::primary_species_17;
      break;
    case 18:
      numdens[n - 1] = unit_test_rp::primary_species_18;
      break;

    }
  }

  //scale number densities by initial ninit
  for (n = 0; n < NumSpec; ++n) {
    numdens[n] *= unit_test_rp::ninit;
  }

  //if metallicity is 0, reset metal number densities to 0
  if (metal == 0) {
    for (n = 0; n < NumSpec; ++n) {
      if ((n < 2) || (n > 6)) {
        state.xn[n] = 0.0;
      }
    }
  }


  // Echo initial conditions at burn and fill burn state input

  std::cout << "Redshift: " << network_rp::redshift << std::endl;
  std::cout << "Metallicity: " << metal << std::endl;
  std::cout << "Dust2gas Ratio: " << network_rp::dust2gas_ratio << std::endl;
  std::cout << " " << std::endl;


  std::cout << "Maximum Time (s): " << unit_test_rp::tmax << std::endl;
  std::cout << "State Temperature (K): " << unit_test_rp::temperature << std::endl;
  for (int n = 0; n < NumSpec; ++n) {
    std::cout << "Number Density input (" << short_spec_names_cxx[n]
              << "): " << numdens[n] << std::endl;
  }

  state.T = unit_test_rp::temperature;

  // find the density in g/cm^3
  amrex::Real rhotot = 0.0_rt;
  amrex::Real sum_numdens = 0.0_rt;
  for (n = 0; n < NumSpec; ++n) {
    state.xn[n] = numdens[n];
    rhotot += state.xn[n] * spmasses[n]; // spmasses contains the masses of all
                                         // species, defined in EOS
    sum_numdens += state.xn[n];
  }

  state.rho = rhotot;
  std::cout << "rho: " << rhotot << ", dd: " << sum_numdens << std::endl;

  // call the EOS to set initial internal energy e
  eos(eos_input_rt, state);

  std::cout << "initial eint: " << state.e << std::endl;


  std::ostringstream oss;
  std::ostringstream oss1;
  std::ostringstream oss2;
  oss << std::fixed << std::setprecision(2) << unit_test_rp::ninit;
  oss1 << std::fixed << std::setprecision(2) << network_rp::chi;
  oss2 << std::fixed << std::setprecision(2) << metal;
  std::string Nfile = oss.str();
  std::string Chifile = oss1.str();
  std::string Metalfile = oss2.str();
  std::replace(Nfile.begin(), Nfile.end(), '.', '_');
  std::replace(Chifile.begin(), Chifile.end(), '.', '_');
  std::replace(Metalfile.begin(), Metalfile.end(), '.', '_');

  // name of output file
  std::string filename = "State/state_over_time_n" + Nfile + "_chi" + Chifile + "_met" + Metalfile + ".txt";
  std::ofstream state_over_time(filename);

  // save the initial state -- we'll use this to determine
  // how much things changed over the entire burn
  burn_t state_in = state;

  // output the data in columns, one line per timestep
  state_over_time << std::setw(10) << "# Time";
  state_over_time << std::setw(15) << "NumberDensity";
  state_over_time << std::setw(15) << "Density";
  state_over_time << std::setw(15) << "Tgas";
  state_over_time << std::setw(15) << "Tdust";
  for (x = 0; x < NumSpec; ++x) {
    const std::string &element = short_spec_names_cxx[x];
    state_over_time << std::setw(15) << element;
  }
    state_over_time << std::setw(15) << "HeatPE";
    state_over_time << std::setw(15) << "HeatCR";
    state_over_time << std::setw(15) << "CoolCplus";
    state_over_time << std::setw(15) << "CoolC0";
    state_over_time << std::setw(15) << "CoolDustcoll";
    state_over_time << std::setw(15) << "CoolDustrec";
    state_over_time << std::setw(15) << "CoolCO";
    state_over_time << std::setw(15) << "CoolO0";
    state_over_time << std::setw(15) << "CoolH2";
    state_over_time << std::setw(15) << "CoolLyA";
    state_over_time << std::setw(15) << "grCharge";

    state_over_time << std::endl;

  amrex::Real t = 0.0;

  state.heatPE = 0.0;
  state.heatCR = 0.0;
  state.coolCplus = 0.0;
  state.coolC0 = 0.0;
  state.coolDustcoll = 0.0;
  state.coolDustrec = 0.0;
  state.coolCO = 0.0;
  state.coolO0 = 0.0;
  state.coolH2 = 0.0;
  state.coolLyA = 0.0;

  state_over_time << std::setw(10) << t;
  state_over_time << std::setw(15) << sum_numdens;
  state_over_time << std::setw(15) << state.rho;
  state_over_time << std::setw(15) << state.T;
  //state_over_time << std::setw(15) << state.e * C::m_p /(1.5*C::k_B*((1-2*state.xn[3]/sum_numdens) + state.xn[3]/sum_numdens+state.xn[2]/sum_numdens+0.1));
  state_over_time << std::setw(15) << state.aux[0];
  for (x = 0; x < NumSpec; ++x) {
    state_over_time << std::setw(15) << state.xn[x];
  }
  state_over_time << std::setw(15) << state.heatPE;
  state_over_time << std::setw(15) << state.heatCR;
  state_over_time << std::setw(15) << state.coolCplus;
  state_over_time << std::setw(15) << state.coolC0;
  state_over_time << std::setw(15) << state.coolDustcoll;
  state_over_time << std::setw(15) << state.coolDustrec;
  state_over_time << std::setw(15) << state.coolCO;
  state_over_time << std::setw(15) << state.coolO0;
  state_over_time << std::setw(15) << state.coolH2;
  state_over_time << std::setw(15) << state.coolLyA;
  state_over_time << std::setw(15) << network_rp::chi*std::sqrt(state.T)/state.xn[2]; // gr charge rate
  state_over_time << std::endl;

  // loop over steps, burn, and output the current state
  // the loop below is similar to that used in krome and GPUAstroChem

  for (n = 0; n < unit_test_rp::nsteps; n++) {

    amrex::Real rhotmp = 0.0_rt;

    for (nn = 0; nn < NumSpec; ++nn) {
      rhotmp += state.xn[nn] * spmasses[nn];
    }

    // find the freefall time
    amrex::Real tff = std::sqrt(M_PI * 3.0 / (32.0 * rhotmp * grav_constant));
    amrex::Real dt = unit_test_rp::tff_reduc * tff;

    // stop the test if dt is very small
    if (dt < 10) {
      break;
    }


    // update the number density of electrons due to charge conservation
    balance_charge(state);

    state.rho = rhotmp;

    // call the EOS to scale internal energy e
    eos(eos_input_rt, state);

    //std::cout << "before burn: " << state.rho << ", " << state.T << ", " << state.xn << ", " << state.e << std::endl;

    integrator_rp::ode_max_dt = dt*1e0;
    // do the actual integration

    burner(state, dt);

    // update the number density of electrons due to charge conservation
    balance_charge(state);

    // get the updated T
    eos(eos_input_re, state);

    //state.T = unit_test_rp::temperature; // keep T constant

    t += dt;

    // get number density
    // make abundance 0 for all metals if metallicity is 0
    sum_numdens = 0.0;
    for (nn = 0; nn < NumSpec; ++nn) {
      if (metal == 0 && ((nn < 2) || (nn > 6))) {
        state.xn[nn] = 0.0;
      }
      sum_numdens += state.xn[nn];
    }

    state_over_time << std::setw(10) << t;
    state_over_time << std::setw(15) << sum_numdens;
    state_over_time << std::setw(15) << state.rho;
    state_over_time << std::setw(12) << state.T;
    //state_over_time << std::setw(15) << state.e * C::m_p /(1.5*C::k_B*((1-2*state.xn[3]/sum_numdens) + state.xn[3]/sum_numdens+state.xn[2]/sum_numdens+0.1));
    state_over_time << std::setw(12) << state.aux[0];
    for (x = 0; x < NumSpec; ++x) {
      state_over_time << std::setw(15) << state.xn[x];
    }
    state_over_time << std::setw(15) << state.heatPE/sum_numdens;
    state_over_time << std::setw(15) << state.heatCR/sum_numdens;
    state_over_time << std::setw(15) << state.coolCplus/sum_numdens;
    state_over_time << std::setw(15) << state.coolC0/sum_numdens;
    state_over_time << std::setw(15) << state.coolDustcoll;
    state_over_time << std::setw(15) << state.coolDustrec;
    state_over_time << std::setw(15) << state.coolCO/sum_numdens;
    state_over_time << std::setw(15) << state.coolO0/sum_numdens; 
    state_over_time << std::setw(15) << state.coolH2/sum_numdens;
    state_over_time << std::setw(15) << state.coolLyA/sum_numdens;
    state_over_time << std::setw(15) << network_rp::chi*std::sqrt(state.T)/state.xn[2]; // gr charge rate
    state_over_time << std::endl;
    std::cout << "step " << n << " done with dt = " << dt << std::endl;

  }
  state_over_time.close();

  // output diagnostics to the terminal
  std::cout << "------------------------------------" << std::endl;
  std::cout << "successful? " << state.success << std::endl;

  std::cout << "------------------------------------" << std::endl;
  std::cout << "T initial = " << state_in.T << std::endl;
  std::cout << "T final =   " << state.T << std::endl;
  //std::cout << "T final from eint =   " << state.e * C::m_p /(1.5*C::k_B*((1-2*state.xn[3]/sum_numdens) + state.xn[3]/sum_numdens+state.xn[2]/sum_numdens+0.1)) << std::endl;
  //std::cout << "T final from eint =   " << state.e * state.mu * C::m_p / (1.5 * C::k_B) << std::endl;
  std::cout << "Tdust initial = " << state_in.aux[0] << std::endl;
  std::cout << "Tdust final =   " << state.aux[0] << std::endl;
  std::cout << "Eint initial = " << state_in.e << std::endl;
  std::cout << "Eint final =   " << state.e << std::endl; 
  std::cout << "rho initial = " << state_in.rho << std::endl;
  std::cout << "rho final =   " << state.rho << std::endl;
  std::cout << "numdens final =   " << sum_numdens << std::endl;
  std::cout << "HeatPE final =   " << state.heatPE/sum_numdens << std::endl;
  std::cout << "HeatCR final =   " << state.heatCR/sum_numdens << std::endl;
  std::cout << "CoolCplus final =   " << state.coolCplus/sum_numdens << std::endl;
  std::cout << "CoolC0 final =   " << state.coolC0/sum_numdens << std::endl;
  std::cout << "CoolDustcoll final =   " << state.coolDustcoll << std::endl;
  std::cout << "CoolDustrec final =   " << state.coolDustrec << std::endl;
  std::cout << "CoolCO final =   " << state.coolCO/sum_numdens << std::endl;
  std::cout << "CoolO0 final =   " << state.coolO0/sum_numdens << std::endl;
  std::cout << "CoolH2 final =   " << state.coolH2/sum_numdens << std::endl;
  std::cout << "CoolLyA final =   " << state.coolLyA/sum_numdens << std::endl;
  std::cout << "grCharge final =   " << network_rp::chi*std::sqrt(state.T)/state.xn[2] << std::endl;
  std::cout << "------------------------------------" << std::endl;
  std::cout << "New number densities: " << std::endl;
  for (n = 0; n < NumSpec; ++n) {
    std::cout << state.xn[n] << std::endl;
  }

  return state.success;
}
#endif