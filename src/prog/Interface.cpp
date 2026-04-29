// Copyright (C) 2024 Lisa Biermann, Margarete Mühlleitner, Rui Santos, João
// Viana SPDX-FileCopyrightText: 2021 Philipp Basler, Margarete Mühlleitner and
// Jonas Müller
//
// SPDX-License-Identifier: GPL-3.0-or-later

/**
 * @file
 * This program calculates properties of graviational waves sourced by phase
 * transitions
 *
 */

#include "BSMPT/bounce_solution/bounce_solution.h"
#include "BSMPT/minimum_tracer/minimum_tracer.h"
#include <BSMPT/models/IncludeAllModels.h>
#include <BSMPT/transition_tracer/transition_tracer.h>
#include <BSMPT/utility/Logger.h>
#include <BSMPT/utility/parser.h>
#include <BSMPT/utility/utility.h>
#include <Eigen/Dense>
#include <iostream>
#include <stdlib.h> // for atoi, EXIT_FAILURE
#include <string>   // for string, operator<<
#include <vector>   // for vector

using namespace std;
using namespace BSMPT;


extern "C" {double testing2HDM(double l1, double l2, double l3, double l4, double l5, double m12, double tanh_beta,
				double yukawa_type) {
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::R2HDM};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{300};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Percolation};
  

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  // linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  linestr = std::to_string(l1) + "\t" + std::to_string(l2) + "\t" + std::to_string(l3) + "\t" + std::to_string(l4)
    + "\t" + std::to_string(l5) + "\t" + std::to_string(m12) + "\t" + std::to_string(tanh_beta) + "\t"
    + std::to_string(yukawa_type);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);


  

  CheckEWSymmetryRestoration = 0;
  CheckNLOStability = 0;

  user_input input{modelPointer,
		   templow,
		   temphigh,
		   UserDefined_vwall,
		   perc_prbl,
		   compl_prbl,
		   UserDefined_epsturb,
		   MaxPathIntegrations,
		   UseMultiStepPTMode,
		   num_check_pts,
		   CheckEWSymmetryRestoration,
		   CheckNLOStability,
		   WhichMinimizer,
		   UseMultithreading,
		   true,
		   WhichTransitionTemperature};

  // Do the calculation of the phase transition
  TransitionTracer trans(input);

  auto output = trans.output_store;
  
  return 0.0;
}
}


extern "C" {double getGstar2HDM(double l1, double l2, double l3, double l4, double l5, double m12, double tanh_beta,
				double yukawa_type) {
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::R2HDM};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{300};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Percolation};
  

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  // linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  linestr = std::to_string(l1) + "\t" + std::to_string(l2) + "\t" + std::to_string(l3) + "\t" + std::to_string(l4)
    + "\t" + std::to_string(l5) + "\t" + std::to_string(m12) + "\t" + std::to_string(tanh_beta) + "\t"
    + std::to_string(yukawa_type);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  BounceSolution bc = BounceSolution(modelPointer);

  double res = 0.0;
  res = bc.GetGstar();
  return res;
    
  // auto start = std::chrono::high_resolution_clock::now();

  // CheckEWSymmetryRestoration = 0;
  // CheckNLOStability = 0;

  // user_input input{modelPointer,
  // 		   templow,
  // 		   temphigh,
  // 		   UserDefined_vwall,
  // 		   perc_prbl,
  // 		   compl_prbl,
  // 		   UserDefined_epsturb,
  // 		   MaxPathIntegrations,
  // 		   UseMultiStepPTMode,
  // 		   num_check_pts,
  // 		   CheckEWSymmetryRestoration,
  // 		   CheckNLOStability,
  // 		   WhichMinimizer,
  // 		   UseMultithreading,
  // 		   true,
  // 		   WhichTransitionTemperature};

  // // Do the calculation of the phase transition
  // TransitionTracer trans(input);

  // auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
  // 		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  // BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
  // 		       "Took\t" + std::to_string(time) + " seconds.\n");

  // auto output = trans.output_store;

  // // Check if found a phase transition!
  // if (output.vec_trans_data.size() == 0) {
  //   // Verbose output, maybe better to comment out
  //   std::cout << "Did not find phase transition for:" << std::endl;
  //   std::cout << "gDS    = " << gDS << std::endl;
  //   std::cout << "lambda = " << lambda << std::endl;
  //   std::cout << "vev    = " << vev << std::endl;
  //   std::cout << "Tmax   = " << Tmax << std::endl;
  //   return 0.0;
  // }
  
  // // Return the nucleation temperature
  // double res = output.vec_trans_data.at(0).nucl_temp.value_or(EmptyValue);
}
}


extern "C" {double getNuclTempFullPot(double gDS, double lambda, double vev, double Tmax)
try
{
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{Tmax};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Percolation};
  

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  // linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  linestr = std::to_string(gDS) + "\t" + std::to_string(lambda) + "\t" + std::to_string(vev);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  auto start = std::chrono::high_resolution_clock::now();

  CheckEWSymmetryRestoration = 0;
  CheckNLOStability = 0;

  user_input input{modelPointer,
		   templow,
		   temphigh,
		   UserDefined_vwall,
		   perc_prbl,
		   compl_prbl,
		   UserDefined_epsturb,
		   MaxPathIntegrations,
		   UseMultiStepPTMode,
		   num_check_pts,
		   CheckEWSymmetryRestoration,
		   CheckNLOStability,
		   WhichMinimizer,
		   UseMultithreading,
		   true,
		   WhichTransitionTemperature};

  // Do the calculation of the phase transition
  TransitionTracer trans(input);

  auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
		       "Took\t" + std::to_string(time) + " seconds.\n");

  auto output = trans.output_store;

  // Check if found a phase transition!
  if (output.vec_trans_data.size() == 0) {
    // Verbose output, maybe better to comment out
    std::cout << "Did not find phase transition for:" << std::endl;
    std::cout << "gDS    = " << gDS << std::endl;
    std::cout << "lambda = " << lambda << std::endl;
    std::cout << "vev    = " << vev << std::endl;
    std::cout << "Tmax   = " << Tmax << std::endl;
    return 0.0;
  }
  
  // Return the nucleation temperature
  double res = output.vec_trans_data.at(0).nucl_temp.value_or(EmptyValue);
  return res;
}
catch (int)
{
  double res = 0;
  return res;
  // return EXIT_SUCCESS;
}
catch (exception &e)
{
  Logger::Write(LoggingLevel::Default, e.what());
  std::cout << "Encountered exception for: " << std::endl;
  std::cout << "Did not find phase transition for:" << std::endl;
  std::cout << "gDS    = " << gDS << std::endl;
  std::cout << "lambda = " << lambda << std::endl;
  std::cout << "vev    = " << vev << std::endl;
  std::cout << "Tmax   = " << Tmax << std::endl;
  double res = 0;
  return res;
}
}

extern "C" {double getNuclTempParametrisedPot(double D, double A, double lambda, double T0, double Tmax)
try
{
  // Parameters:
  const auto SMConstants = GetSMConstants();
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DSPARAMETRISED};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{Tmax};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Nucleation};

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  auto start = std::chrono::high_resolution_clock::now();

  CheckEWSymmetryRestoration = 0;
  CheckNLOStability = 0;

  user_input input{modelPointer,
		   templow,
		   temphigh,
		   UserDefined_vwall,
		   perc_prbl,
		   compl_prbl,
		   UserDefined_epsturb,
		   MaxPathIntegrations,
		   UseMultiStepPTMode,
		   num_check_pts,
		   CheckEWSymmetryRestoration,
		   CheckNLOStability,
		   WhichMinimizer,
		   UseMultithreading,
		   true,
		   WhichTransitionTemperature};

  // Do the calculation of the phase transition
  TransitionTracer trans(input);

  auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
		       "Took\t" + std::to_string(time) + " seconds.\n");

  auto output = trans.output_store;

  // Check if found a phase transition 
  if (output.vec_trans_data.size() == 0) {
    std::cout << "Did not find phase transition for:" << std::endl;
    std::cout << "D      = " << D << std::endl;
    std::cout << "A      = " << A << std::endl;
    std::cout << "lambda = " << lambda << std::endl;
    std::cout << "T0     = " << T0 << std::endl;
    std::cout << "Tmax   = " << Tmax << std::endl;
    return 0.0;
  }

  // Return the nucleation temperature
  double res = output.vec_trans_data.at(0).nucl_temp.value_or(EmptyValue);
  return res;
}
catch (int)
{
  double res = 0;
  return res;
  // return EXIT_SUCCESS;
}
catch (exception &e)
{
  Logger::Write(LoggingLevel::Default, e.what());
  std::cout << "Encountered exception for:" << std::endl;
  std::cout << "D      = " << D << std::endl;
  std::cout << "A      = " << A << std::endl;
  std::cout << "lambda = " << lambda << std::endl;
  std::cout << "T0     = " << T0 << std::endl;
  std::cout << "Tmax   = " << Tmax << std::endl;
  double res = 0;
  return res;
}
}

extern "C" {double getPercTempConformal(double gDS, double yDS, double vev, double Tmax)
try
{
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::CONFORMALDM};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{Tmax};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Percolation};

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  linestr = std::to_string(gDS) + "\t" + std::to_string(yDS) + "\t" + std::to_string(vev);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  auto start = std::chrono::high_resolution_clock::now();

  CheckEWSymmetryRestoration = 0;
  CheckNLOStability = 0;

  user_input input{modelPointer,
		   templow,
		   temphigh,
		   UserDefined_vwall,
		   perc_prbl,
		   compl_prbl,
		   UserDefined_epsturb,
		   MaxPathIntegrations,
		   UseMultiStepPTMode,
		   num_check_pts,
		   CheckEWSymmetryRestoration,
		   CheckNLOStability,
		   WhichMinimizer,
		   UseMultithreading,
		   true,
		   WhichTransitionTemperature};

  // Do the calculation of the phase transition
  TransitionTracer trans(input);

  auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
		       "Took\t" + std::to_string(time) + " seconds.\n");

  auto output = trans.output_store;

  // Check if found a phase transition!
  if (output.vec_trans_data.size() == 0) {
    // Verbose output, maybe better to comment out
    std::cout << "Did not find phase transition for:" << std::endl;
    std::cout << "gDS    = " << gDS << std::endl;
    std::cout << "yDS    = " << yDS << std::endl;
    std::cout << "vev    = " << vev << std::endl;
    std::cout << "Tmax   = " << Tmax << std::endl;
    return 0.0;
  }
  
  // Return the nucleation temperature
  double res = output.vec_trans_data.at(0).perc_temp.value_or(EmptyValue);
  double Tnuc = output.vec_trans_data.at(0).nucl_temp.value_or(EmptyValue);
  std::cout << "Tnuc  = " << Tnuc << std::endl;
  std::cout << "Tperc = " << res << std::endl;

  return res;
}
catch (int)
{
  double res = 0;
  return res;
  // return EXIT_SUCCESS;
}
catch (exception &e)
{
  Logger::Write(LoggingLevel::Default, e.what());
  std::cout << "Encountered exception for: " << std::endl;
  std::cout << "Did not find phase transition for:" << std::endl;
  std::cout << "gDS    = " << gDS << std::endl;
  std::cout << "yDS    = " << yDS << std::endl;
  std::cout << "vev    = " << vev << std::endl;
  std::cout << "Tmax   = " << Tmax << std::endl;
  double res = 0;
  return res;
}
}



// ==================================================
// Testing the 2HDM model
// ==================================================

extern "C" {double get2HDM_potential(double type, double L1, double L2, double L3,
				     double L4, double RL5, double RealMMix, double TanBeta,
				     double T) {
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::R2HDM};
  // int firstline{0}, lastline{0};
  double templow{0}, temphigh{T};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Nucleation};
  

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  // linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  // linestr = std::to_string(gDS) + "\t" + std::to_string(lambda) + "\t" + std::to_string(vev);
  linestr = std::to_string(type) + "\t" + std::to_string(L1) + "\t" + std::to_string(L2) + "\t" + std::to_string(L3)
    + "\t" + std::to_string(L4) + "\t" + std::to_string(RL5) + "\t" + std::to_string(RealMMix) + "\t" + std::to_string(TanBeta);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  // Print counterterms
  modelPointer->write();

   // write to output file
  std::ofstream outfile("potential_R2HDM.txt");
  if (!outfile.good())
    {
      return EXIT_FAILURE;
    }

  

  outfile << "vev \t Vtree \t VT \t Vdaisy \t Vct \t Vtot"  << std::endl;
  
  int Nmax = 100;
  for (int i = 0; i < Nmax; i++) {
    const std::vector<double> v = {300.0*(1.0*i)/(1.0*Nmax), 0,
				   0.0, 0.0,
				   0.0, 0.0,
				   0.0, 0.0};
    double Vtree = modelPointer->VTree(v);
    double VT = modelPointer->V1Loop(v, T, 0);
    double Vdaisy = modelPointer->Vdaisy(v, T, 0);
    double Vct = modelPointer->CounterTerm(v);
    double Vtot = modelPointer->VEff(v, T);
    outfile << std::to_string(v[0]) << "\t" << std::to_string(Vtree) << "\t" <<
      std::to_string(VT) << "\t" << std::to_string(Vdaisy) << "\t"
	    << std::to_string(Vct) << "\t" << std::to_string(Vtot) << std::endl;
  }

  std::ofstream outfile_phi2("potential_R2HDM_phi2.txt");
  if (!outfile.good())
    {
      return EXIT_FAILURE;
    }

  outfile_phi2 << "vev \t Vtree \t VT \t Vdaisy \t Vct \t Vtot"  << std::endl;
  
  for (int i = 0; i < Nmax; i++) {
    const std::vector<double> v = {0.0, 0.0,
				   0.0, 0.0,
				   0.0, 0.0,
   				   300.0*(1.0*i)/(1.0*Nmax), 0};
    double Vtree = modelPointer->VTree(v);
    double VT = modelPointer->V1Loop(v, T, 0);
    double Vdaisy = modelPointer->Vdaisy(v, T, 0);
    double Vct = modelPointer->CounterTerm(v);
    double Vtot = modelPointer->VEff(v, T);
    outfile_phi2 << std::to_string(v[0]) << "\t" << std::to_string(Vtree) << "\t" <<
      std::to_string(VT) << "\t" << std::to_string(Vdaisy) << "\t"
	    << std::to_string(Vct) << "\t" << std::to_string(Vtot) << std::endl;
  }


  const std::vector<double> v = {300.0, 0,
				   0.0, 0.0,
				   0.0, 0.0,
				   0.0, 0.0};
  vector<double> gaugemass_sq = modelPointer->GaugeMassesSquared(v, 200.0);
  vector<double> higgsmass_sq = modelPointer->HiggsMassesSquared(v, 200.0);
  vector<double> quarkmass_sq = modelPointer->QuarkMassesSquared(v);
  vector<double> leptonmass_sq = modelPointer->LeptonMassesSquared(v, 200.0);

  for (auto msq : quarkmass_sq) {
    std::cout << "quark mass = " << msq << std::endl;
  }
  for (auto msq : leptonmass_sq) {
    std::cout << "lepton mass = " << msq << std::endl;
  }
  
  for (auto msq : higgsmass_sq) {
    std::cout << "Higgs mass = " << msq << std::endl;
      }
  

  for (auto msq : gaugemass_sq) {
    std::cout << "Gauge mass = " << msq << std::endl;
      }
    

  outfile.close();
  outfile_phi2.close();

  
  
  
  // Write potential to file 
  // modelPointer->VTree()


  // auto start = std::chrono::high_resolution_clock::now();

  // CheckEWSymmetryRestoration = 0;
  // CheckNLOStability = 0;

  // user_input input{modelPointer,
  // 		   templow,
  // 		   temphigh,
  // 		   UserDefined_vwall,
  // 		   perc_prbl,
  // 		   compl_prbl,
  // 		   UserDefined_epsturb,
  // 		   MaxPathIntegrations,
  // 		   UseMultiStepPTMode,
  // 		   num_check_pts,
  // 		   CheckEWSymmetryRestoration,
  // 		   CheckNLOStability,
  // 		   WhichMinimizer,
  // 		   UseMultithreading,
  // 		   true,
  // 		   WhichTransitionTemperature};

  // // Do the calculation of the phase transition
  // TransitionTracer trans(input);

  // auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
  // 		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  // BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
  // 		       "Took\t" + std::to_string(time) + " seconds.\n");

  // auto output = trans.output_store;

  // // Check if found a phase transition!
  // if (output.vec_trans_data.size() == 0) {
  //   // Verbose output, maybe better to comment out
  //   std::cout << "Did not find phase transition for:" << std::endl;
  //   // std::cout << "gDS    = " << gDS << std::endl;
  //   // std::cout << "lambda = " << lambda << std::endl;
  //   // std::cout << "vev    = " << vev << std::endl;
  //   // std::cout << "Tmax   = " << Tmax << std::endl;
  //   return 0.0;
  // }
  
  // // Return the nucleation temperature
  double res = 0.0;
  return res;
}
}


extern "C" {double test2HDM(double type, double L1, double L2, double L3,
			    double L4, double RL5, double RealMMix, double TanBeta,
			    double Tmax)
try
{
  // Parameters:
  const auto SMConstants = GetSMConstants();
  // BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::DARKPHOTON};
  BSMPT::ModelID::ModelIDs Model{ModelID::ModelIDs::R2HDM};
  // int firstline{0}, lastline{0};
  double templow{0.1}, temphigh{300.0};
  double UserDefined_vwall   = 0.95;
  double UserDefined_epsturb = 0.1;
  int MaxPathIntegrations    = 7;
  // std::string inputfile, outputfile;
  bool UseGSL{Minimizer::UseGSLDefault};
  bool UseCMAES{Minimizer::UseLibCMAESDefault};
  bool UseNLopt{Minimizer::UseNLoptDefault};
  int WhichMinimizer{Minimizer::WhichMinimizerDefault};
  bool UseMultithreading{false};
  int UseMultiStepPTMode{-1};
  int CheckEWSymmetryRestoration{1};
  double perc_prbl{.71};
  double compl_prbl{.01};
  int num_check_pts{10};
  int CheckNLOStability{1};
  TransitionTemperature WhichTransitionTemperature{
    TransitionTemperature::Percolation}; // 1 = nucl_approx, 2 = nucl, 3 = perc, 4 = compl
  

  std::shared_ptr<BSMPT::Class_Potential_Origin> modelPointer =
      ModelID::FChoose(Model, SMConstants);

  Logger::Write(LoggingLevel::ProgDetailed, "Created modelpointer ");

  std::string linestr, linestr_store;
  int linecounter   = 1;
  std::size_t count = 0;

  std::vector<std::string> transition_history;
  std::vector<std::string> legend;

  // Prepare input for the model
  // linestr = std::to_string(D) + "\t" + std::to_string(A) + "\t" + std::to_string(lambda) + "\t" + std::to_string(T0);
  // linestr = std::to_string(gDS) + "\t" + std::to_string(lambda) + "\t" + std::to_string(vev);
  linestr = std::to_string(type) + "\t" + std::to_string(L1) + "\t" + std::to_string(L2) + "\t" + std::to_string(L3)
    + "\t" + std::to_string(L4) + "\t" + std::to_string(RL5) + "\t" + std::to_string(RealMMix) + "\t" + std::to_string(TanBeta);
  
  linestr_store = linestr;
  modelPointer->setUseIndexCol(linestr_store);

  std::pair<std::vector<double>, std::vector<double>> parameters =
    modelPointer->initModel(linestr);

  auto start = std::chrono::high_resolution_clock::now();

  CheckEWSymmetryRestoration = 0;
  CheckNLOStability = 0;

  user_input input{modelPointer,
		   templow,
		   temphigh,
		   UserDefined_vwall,
		   perc_prbl,
		   compl_prbl,
		   // UserDefined_epsturb,
		   0.1,
		   MaxPathIntegrations,
		   UseMultiStepPTMode,
		   num_check_pts,
		   CheckEWSymmetryRestoration,
		   CheckNLOStability,
		   WhichMinimizer,
		   UseMultithreading,
		   true,
		   WhichTransitionTemperature};

  // Do the calculation of the phase transition
  TransitionTracer trans(input);

  auto time = std::chrono::duration_cast<std::chrono::milliseconds>(
		 std::chrono::high_resolution_clock::now() - start) .count() / 1000.;

  BSMPT::Logger::Write(BSMPT::LoggingLevel::ProgDetailed,
		       "Took\t" + std::to_string(time) + " seconds.\n");

  auto output = trans.output_store;

  // Check if found a phase transition!
  if (output.vec_trans_data.size() == 0) {
    // Verbose output, maybe better to comment out
    std::cout << "Did not find phase transition for:" << std::endl;
    // std::cout << "gDS    = " << gDS << std::endl;
    // std::cout << "lambda = " << lambda << std::endl;
    // std::cout << "vev    = " << vev << std::endl;
    // std::cout << "Tmax   = " << Tmax << std::endl;
    return 0.0;
  }
  
  // Return the nucleation temperature
  double res = output.vec_trans_data.at(0).nucl_temp.value_or(EmptyValue);
  return res;
}
catch (int)
{
  double res = 0;
  return res;
  // return EXIT_SUCCESS;
}
catch (exception &e)
{
  Logger::Write(LoggingLevel::Default, e.what());
  std::cout << "Encountered exception for: " << std::endl;
  std::cout << "Did not find phase transition for:" << std::endl;
  // std::cout << "gDS    = " << gDS << std::endl;
  // std::cout << "lambda = " << lambda << std::endl;
  // std::cout << "vev    = " << vev << std::endl;
  // std::cout << "Tmax   = " << Tmax << std::endl;
  double res = 0;
  return res;
}
}
