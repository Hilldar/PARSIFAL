#include "Ionization/Ionization.h"
#include <algorithm>
#include <cmath>
using namespace std;
namespace PARSIFAL2{

  Ionization::Ionization(Particle *party, Geometry *geo):
  PrintInfo(false),
  PrintNTuple(PrintNTuple_Ionio),
  particle(party),
  geometry(geo),
  TotalNumberOfPrimary(0),
  TotalNumberOfSecondary(0),
  r_ion(SEED ? SEED + 101 : 0),
  r_delta(SEED ? SEED + 102 : 0)
  {
    if(particle->Get_ParticleID()<=0){
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<> Check the particle ID <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
    }
    else{
      Set_PositionInitial(particle->Get_Position());
      Set_PositionFinal(Measure_PositionFinal());
    }
    if(Get_PrintInfo()){
      cout<<"---- New Ionization ----"<<endl;
      cout<<"Position initial X: "<<Get_PositionInitial().Get_X()<<endl;
      cout<<"Position initial Y: "<<Get_PositionInitial().Get_Y()<<endl;
      cout<<"Position initial Z: "<<Get_PositionInitial().Get_Z()<<endl;
      cout<<"Position initial T: "<<Get_PositionInitial().Get_T()<<endl;
      cout<<"Position final   X: "<<Get_PositionFinal().Get_X()<<endl;
      cout<<"Position final   Y: "<<Get_PositionFinal().Get_Y()<<endl;
      cout<<"Position final   Z: "<<Get_PositionFinal().Get_Z()<<endl;
      cout<<"Position final   T: "<<Get_PositionFinal().Get_T()<<endl;
      cout<<"----------------------"<<endl;
    }
  };

  void Ionization::UpdatePosition(Particle *party)  {
    particle = party;
    Set_PositionInitial(particle->Get_Position());
    Set_PositionFinal(Measure_PositionFinal());
    if(Get_PrintInfo()){
      cout<<"---- New Ionization ----"<<endl;
      cout<<"Position initial X: "<<Get_PositionInitial().Get_X()<<endl;
      cout<<"Position initial Y: "<<Get_PositionInitial().Get_Y()<<endl;
      cout<<"Position initial Z: "<<Get_PositionInitial().Get_Z()<<endl;
      cout<<"Position initial T: "<<Get_PositionInitial().Get_T()<<endl;
      cout<<"Position final   X: "<<Get_PositionFinal().Get_X()<<endl;
      cout<<"Position final   Y: "<<Get_PositionFinal().Get_Y()<<endl;
      cout<<"Position final   Z: "<<Get_PositionFinal().Get_Z()<<endl;
      cout<<"Position final   T: "<<Get_PositionFinal().Get_T()<<endl;
      cout<<"----------------------"<<endl;
    }
  };

  Position Ionization::Measure_PositionFinal(){
    double x = Get_PositionInitial().Get_X() + Get_Geometry()->Get_DriftGap()*TMath::Tan(Get_Particle()->Get_AngleXZ());
    double y = Get_PositionInitial().Get_Y() + Get_Geometry()->Get_DriftGap()*TMath::Tan(Get_Particle()->Get_AngleYZ());
    double z = Get_PositionInitial().Get_Z() + Get_Geometry()->Get_DriftGap();
    double t = Get_PositionInitial().Get_T();
    Position pos(x,y,z,t);
    return pos;
  }
  
  vector<Primary*> Ionization::PrimaryIonization(){
    vector<Primary*> primi;
    int totalnumberofprimary=0;
    int totalnumberofsecondary=0;
    double x0 = Get_PositionInitial().Get_X();
    double y0 = Get_PositionInitial().Get_Y();
    double z0 = Get_PositionInitial().Get_Z();
    double x1 = Get_PositionFinal().Get_X();
    double y1 = Get_PositionFinal().Get_Y();
    double z1 = Get_PositionFinal().Get_Z();
    double time = Get_PositionInitial().Get_T();
    double track_length_limit = TMath::Sqrt(pow((x1 - x0),2) + pow((y1 - y0),2) + pow((z1 - z0),2));
    double n_ion_mm = Get_Particle()->Get_MeanPrimary();
    double track_length = 0;
    if(Single_Electron){
      //Position pos(r->Gaus(0,geometry->Get_Pitch1()),r->Gaus(0,geometry->Get_Pitch2()),0,n_ns/5.);
      Position pos(0,0,0,n_ns/5.); 
      Primary *primo = new Primary(pos,1);
      primi.push_back(primo);
      totalnumberofprimary=1;
      totalnumberofsecondary=1;
      //Position pos2(0.4,0,0,n_ns/5.);
      //Primary *secondo = new Primary(pos2,1);
      //primi.push_back(secondo);
      //totalnumberofsecondary=2;
      if(Get_PrintInfo()){
        cout<<"---- New primary ionization ----"<<endl;
        cout<<"Position X         : "<<primo->Get_Position().Get_X()<<endl;
        cout<<"Position Y         : "<<primo->Get_Position().Get_Y()<<endl;
        cout<<"Position Z         : "<<primo->Get_Position().Get_Z()<<endl;
        cout<<"Position T         : "<<primo->Get_Position().Get_T()<<endl;
        cout<<"Number of secondary: "<<primo->Get_NumberOfSecondary()<<endl;
        cout<<"----------------------"<<endl;
      }
    }
    else if(Square_Wave){
      cout<<"Square Wave Injection - Lenght: "<<SW_Lenght<<" - Amplitude: "<<SW_Amplitude<<endl;
    }
    else if(Fix_Ionization){
      for(int ii=0;ii<FIX_IONIZATION;ii++){
	Position pos(0,0,(z1-z0)-(((z1-z0)*ii+0.001)/FIX_IONIZATION)-0.001,n_ns/5.);
	Primary *primo = new Primary(pos,1);
	primi.push_back(primo);
	totalnumberofprimary++;
	totalnumberofsecondary++;
	if(Get_PrintInfo()){
	  cout<<"---- New primary ionization ----"<<endl;
	  cout<<"Position X         : "<<primo->Get_Position().Get_X()<<endl;
	  cout<<"Position Y         : "<<primo->Get_Position().Get_Y()<<endl;
	  cout<<"Position Z         : "<<primo->Get_Position().Get_Z()<<endl;
	  cout<<"Position T         : "<<primo->Get_Position().Get_T()<<endl;
	  cout<<"Number of secondary: "<<primo->Get_NumberOfSecondary()<<endl;
	  cout<<"----------------------"<<endl;
	}
      }
    }
    else while(1 && !NO_PrimaryIonization) {
	// Generate primary electrons
	double u = r_ion.Uniform(0, 1);
	// Step along the straight-line trajectory [x0, z0] -> [x1, z1]
	double dl_extracted = -(1./n_ion_mm) * TMath::Log(1 - u);
	track_length += dl_extracted;
	if(track_length > track_length_limit) break;
	double t = (track_length_limit - track_length)/track_length_limit;
	double tmp_z = z0 * t + z1 * (1 - t);
	double x = x0 * t + x1 * (1 - t);
	double y = y0 * t + y1 * (1 - t);
	if(tmp_z<=z0||tmp_z>=z1){if(Get_PrintInfo())cout<<"Compute z outside gas gap"<<endl;break;}
	// Generate secondary electrons from the tabulated n = 1..200 CDF
	int n_elec=0;
	double prob = r_ion.Rndm();
	for(int j=0;j<200;j++){
	  n_elec=j+1;
	  if(prob<Get_Particle()->Get_ProbabilitySecondary(j)) break;
	}
	if(n_elec>200){if(Get_PrintInfo())cout<<"increase the size above 200"<<endl;n_elec=200;}

	// Opt-in Rutherford 1/n^2 knock-on tail extension beyond the 200-electron table cutoff.
	// Using the law of total probability, mixing (1 - p_tail)*F_trunc(n<=200) with
	// p_tail = C_ruth * (1/200.5 - 1/(n_max+0.5)) restores the exact 1/n survival curve
	// continuously from n = 50 up to n_max (default 2000 e- ~ 52 keV).
	if(Enable_Delta_Rays && Delta_Ray_Max_Elec > 200){
	  const double c_ruth = (Get_Particle()->Get_ParticleID() == 1) ? 0.1378 : 0.1351;
	  const double inv_nmin = 1.0 / 200.5;
	  const double inv_nmax = 1.0 / (static_cast<double>(Delta_Ray_Max_Elec) + 0.5);
	  const double p_tail = c_ruth * (inv_nmin - inv_nmax);
	  if(r_delta.Uniform(0.0, 1.0) < p_tail){
	    const double u_ruth = r_delta.Uniform(0.0, 1.0);
	    const double n_cont = 1.0 / (inv_nmin - u_ruth * (inv_nmin - inv_nmax));
	    n_elec = std::clamp(static_cast<int>(std::llround(n_cont)), 201, Delta_Ray_Max_Elec);
	  }
	}

	const double z_primary = z0 + z1 - tmp_z;
	totalnumberofprimary++;

	if(Enable_Delta_Rays && n_elec >= 4){
	  // Opt-in delta-ray lateral range model (Kobetich-Katz / Sauli practical range):
	  // R_pr [mg/cm^2] = 710 * (E_delta [MeV])^1.72, divided by gas density rho [mg/cm^3].
	  // Gas densities at 20 C, 1 atm: 2.41 mg/cm^3 (Ar/CO2/CF4 45:15:40, ID=2) or 1.74 mg/cm^3 (Ar/iC4H10 90:10, ID=1).
	  const double rho_mg_cm3 = (Get_Particle()->Get_ParticleID() == 1) ? 1.74 : 2.41;
	  const double w_ion_MeV  = (Get_Particle()->Get_ParticleID() == 1) ? 25.0e-6 : 26.0e-6;
	  const double e_delta_MeV = static_cast<double>(n_elec) * w_ion_MeV;
	  const double range_mm = (710.0 * std::pow(e_delta_MeV, 1.72) / rho_mg_cm3) * 10.0; // cm -> mm

	  // Isotropic 3D effective direction after strong multiple Coulomb scattering of keV electrons
	  const double cos_th = r_delta.Uniform(-1.0, 1.0);
	  const double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
	  const double phi    = r_delta.Uniform(0.0, TMath::TwoPi());
	  const double ux = sin_th * std::cos(phi);
	  const double uy = sin_th * std::sin(phi);
	  const double uz = cos_th;

	  // Active readout X window (leave 1-strip margin for transverse diffusion)
	  const int    n1_strip = geometry->Get_NumberOfStrip1();
	  const double pitch1   = geometry->Get_Pitch1();
	  const bool   clip_x   = (n1_strip > 4 && pitch1 > 0.0 && geometry->Get_Type() != 2);
	  const double x_min_ok = (-0.5 * n1_strip + 0.5) * pitch1;
	  const double x_max_ok = ( 0.5 * n1_strip - 2.0) * pitch1;

	  // Deposit secondary electrons along the delta-ray track using the analytical Bragg-curve
	  // inverse CDF s(U) = R * (1 - (1 - U)^1.72) matching dE/ds for R ~ E^1.72.
	  // Electrons exiting the gas gap [z0, z1] are absorbed by the cathode/anode foil.
	  for(int ie = 0; ie < n_elec; ie++){
	    const double u_bragg = r_delta.Uniform(0.0, 1.0);
	    const double s_mm = range_mm * (1.0 - std::pow(1.0 - u_bragg, 1.72));
	    const double xs = x + s_mm * ux;
	    const double ys = y + s_mm * uy;
	    const double zs = z_primary + s_mm * uz;
	    if(zs <= z0 || zs >= z1) continue;
	    if(clip_x && (xs <= x_min_ok || xs >= x_max_ok)) continue;
	    Position pos_sub(xs, ys, zs, time);
	    primi.push_back(new Primary(pos_sub, 1));
	    totalnumberofsecondary++;
	  }
	} else {
	  totalnumberofsecondary+=n_elec;
	  Position pos(x,y,z_primary,time);
	  Primary *primo = new Primary(pos,n_elec);
	  primi.push_back(primo);
	  if(Get_PrintInfo()){
	    cout<<"---- New primary ionization ----"<<endl;
	    cout<<"Position X         : "<<primo->Get_Position().Get_X()<<endl;
	    cout<<"Position Y         : "<<primo->Get_Position().Get_Y()<<endl;
	    cout<<"Position Z         : "<<primo->Get_Position().Get_Z()<<endl;
	    cout<<"Position T         : "<<primo->Get_Position().Get_T()<<endl;
	    cout<<"Number of secondary: "<<primo->Get_NumberOfSecondary()<<endl;
	    cout<<"----------------------"<<endl;      
	  }
	}
      }
    if(!primi.empty() || !NO_PrimaryIonization) Set_TotalNumberOfPrimary(totalnumberofprimary);
    else if (!NO_SecondaryIonization) Set_TotalNumberOfPrimary(1);
    else Set_TotalNumberOfPrimary(0);
    Set_TotalNumberOfSecondary(totalnumberofsecondary);
    if(Get_PrintInfo()){
      cout<<"---- Ionization completed ----"<<endl;
      cout<<"Total number of primary electrons  : "<<Get_TotalNumberOfPrimary()<<endl;
      cout<<"Total number of secondary electrons: "<<Get_TotalNumberOfSecondary()<<endl;
      cout<<"----------------------"<<endl;      
    }
    
    return primi;
  };

  vector<Secondary*> Ionization::SecondaryIonization(vector<Primary*> primary){
    vector<Secondary*> secondary;
    if(primary.empty()) return secondary;
    for(size_t iprimi=0;iprimi<primary.size();iprimi++){
      for(int iele=0; iele<primary.at(iprimi)->Get_NumberOfSecondary();iele++){
        Position pos = primary.at(iprimi)->Get_Position();
        Secondary *second = new Secondary(static_cast<int>(iprimi), pos, pos);
        secondary.push_back(second);
      }
    }
    return secondary;
  };
}


