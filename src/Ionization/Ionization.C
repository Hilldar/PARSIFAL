#include "Ionization/Ionization.h"
#include <algorithm>
#include <cmath>
using namespace std;
namespace PARSIFAL2{

  namespace {
    constexpr double kElectronMassMeV = 0.51099895;

    // Build an orthonormal basis (e1, e2) perpendicular to unit vector u
    void BuildOrthonormalBasis(double ux, double uy, double uz,
                               double& e1x, double& e1y, double& e1z,
                               double& e2x, double& e2y, double& e2z) {
      if (std::abs(uz) < 0.9) {
        const double inv = 1.0 / std::sqrt(ux * ux + uy * uy);
        e1x = -uy * inv;
        e1y =  ux * inv;
        e1z =  0.0;
      } else {
        const double inv = 1.0 / std::sqrt(uy * uy + uz * uz);
        e1x =  0.0;
        e1y = -uz * inv;
        e1z =  uy * inv;
      }
      e2x = uy * e1z - uz * e1y;
      e2y = uz * e1x - ux * e1z;
      e2z = ux * e1y - uy * e1x;
    }

    // Rotate unit vector (ux, uy, uz) by polar cosine cos_th and azimuth phi
    void RotateDirection(double& ux, double& uy, double& uz, double cos_th, double phi) {
      cos_th = std::clamp(cos_th, -1.0, 1.0);
      const double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
      double e1x, e1y, e1z, e2x, e2y, e2z;
      BuildOrthonormalBasis(ux, uy, uz, e1x, e1y, e1z, e2x, e2y, e2z);
      const double cphi = std::cos(phi);
      const double sphi = std::sin(phi);
      const double nx = cos_th * ux + sin_th * (cphi * e1x + sphi * e2x);
      const double ny = cos_th * uy + sin_th * (cphi * e1y + sphi * e2y);
      const double nz = cos_th * uz + sin_th * (cphi * e1z + sphi * e2z);
      const double inv = 1.0 / std::sqrt(nx * nx + ny * ny + nz * nz);
      ux = nx * inv;
      uy = ny * inv;
      uz = nz * inv;
    }

    // Apply 3D multiple Coulomb scattering deflection with projected RMS angle theta_rms [rad]
    void ApplyMCS(double& ux, double& uy, double& uz, double theta_rms, TRandom3& rng) {
      if (theta_rms <= 1e-6) return;
      const double tx = rng.Gaus(0.0, theta_rms);
      const double ty = rng.Gaus(0.0, theta_rms);
      const double th = std::sqrt(tx * tx + ty * ty);
      const double phi = std::atan2(ty, tx);
      RotateDirection(ux, uy, uz, std::cos(th), phi);
    }

    // Rohrlich-Carlson Bethe-Bloch collision stopping power for electrons in gas [MeV/mm]
    double ElectronStoppingPower_MeV_mm(double T_MeV, double rho_g_cm3, double Z_over_A, double I_MeV) {
      const double T = std::max(T_MeV, 5.0e-4);
      const double tau = T / kElectronMassMeV;
      const double gamma = 1.0 + tau;
      const double beta2 = std::max(1.0 - 1.0 / (gamma * gamma), 1.0e-6);
      const double f_minus = (1.0 - beta2) * (1.0 + tau * tau / 8.0 - (2.0 * tau + 1.0) * std::log(2.0));
      const double arg = std::max(0.5 * T * T * (tau + 2.0) / (I_MeV * I_MeV), 1.05);
      const double dEdx_MeV_cm = 0.5 * 0.307075 * Z_over_A * (rho_g_cm3 / beta2) * (std::log(arg) + f_minus);
      return 0.1 * std::max(dEdx_MeV_cm, 1.0e-6);
    }

    // Highland formula for projected MCS RMS angle [rad] over step ds_mm in medium with radiation length X0_mm
    double HighlandThetaRMS(double T_MeV, double ds_mm, double X0_mm) {
      const double T = std::max(T_MeV, 5.0e-4);
      const double p = std::sqrt(T * (T + 2.0 * kElectronMassMeV));
      const double beta = p / (T + kElectronMassMeV);
      const double beta_p = std::max(beta * p, 1.0e-4);
      const double x_rel = std::max(ds_mm / X0_mm, 1.0e-9);
      const double log_corr = std::max(0.2, 1.0 + 0.038 * std::log(x_rel));
      return (13.6 / beta_p) * std::sqrt(x_rel) * log_corr;
    }

    // Sample cathode-extracted delta-ray exit kinetic energy [MeV] from broken power-law
    // calibrated to 3D Moller + Bethe-Bloch + MCS simulation of 1.6 mm FR4 + 15 um Cu
    // (ExternalSim/20261215_R2_delta_rays): T^-0.2 in [5 keV, 700 keV], T^-2.0 in [700 keV, 50 MeV].
    double SampleCathodeDeltaEnergyMeV(TRandom3& rng) {
      constexpr double T_min   = 0.005;
      constexpr double T_break = 0.700;
      constexpr double T_max   = 50.0;
      // Integrals normalized to f(T_break) = 1
      const double I_low  = T_break * (1.0 - std::pow(T_min / T_break, 0.8)) / 0.8;
      const double I_high = T_break * (1.0 - T_break / T_max);
      const double p_low  = I_low / (I_low + I_high);
      const double u = rng.Uniform(0.0, 1.0);
      if (u < p_low) {
        const double u_sub = rng.Uniform(0.0, 1.0);
        const double a = std::pow(T_min, 0.8);
        const double b = std::pow(T_break, 0.8);
        return std::pow(a + u_sub * (b - a), 1.25);
      } else {
        const double u_sub = rng.Uniform(0.0, 1.0);
        const double inv_a = 1.0 / T_break;
        const double inv_b = 1.0 / T_max;
        return 1.0 / (inv_a - u_sub * (inv_a - inv_b));
      }
    }

    // Propagate a 3D delta ray step-by-step in gas with Bethe-Bloch dE/ds + Highland MCS,
    // depositing secondary ionization electrons into primi inside [z0, z1] and active X window.
    int PropagateDeltaRay3D(double x, double y, double z,
                            double ux, double uy, double uz,
                            double T_MeV, double z0, double z1, double time,
                            double rho_g_cm3, double Z_over_A, double I_MeV,
                            double X0_mm, double w_ion_MeV,
                            bool clip_x, double x_min_ok, double x_max_ok,
                            int max_elec, TRandom3& rng,
                            vector<Primary*>& primi) {
      int n_deposited = 0;
      constexpr int kMaxSteps = 300;
      for (int istep = 0; istep < kMaxSteps && T_MeV > w_ion_MeV && n_deposited < max_elec; ++istep) {
        const double dEdx = ElectronStoppingPower_MeV_mm(T_MeV, rho_g_cm3, Z_over_A, I_MeV);
        double ds_mm = std::min(0.15, std::max(0.02, 0.25 * T_MeV / dEdx));
        // Trim step if it would cross the anode/cathode plane
        if (uz < -1e-9 && z + ds_mm * uz < z0) {
          ds_mm = std::max(0.0, (z0 - z) / uz);
        } else if (uz > 1e-9 && z + ds_mm * uz > z1) {
          ds_mm = std::max(0.0, (z1 - z) / uz);
        }
        if (ds_mm <= 1e-6) break;

        const double dE_MeV = std::min(T_MeV, dEdx * ds_mm);
        const double mean_e = dE_MeV / w_ion_MeV;
        int n_step = (mean_e > 0.0) ? rng.Poisson(mean_e) : 0;
        if (n_deposited + n_step > max_elec) n_step = max_elec - n_deposited;

        for (int ie = 0; ie < n_step; ++ie) {
          const double f = rng.Uniform(0.0, 1.0);
          const double xs = x + f * ds_mm * ux;
          const double ys = y + f * ds_mm * uy;
          const double zs = z + f * ds_mm * uz;
          if (zs <= z0 || zs >= z1) continue;
          if (clip_x && (xs <= x_min_ok || xs >= x_max_ok)) continue;
          Position pos_sub(xs, ys, zs, time);
          primi.push_back(new Primary(pos_sub, 1));
          n_deposited++;
        }

        x += ds_mm * ux;
        y += ds_mm * uy;
        z += ds_mm * uz;
        T_MeV -= dE_MeV;
        if (z <= z0 + 1e-6 || z >= z1 - 1e-6 || T_MeV <= w_ion_MeV) break;
        if (clip_x && (x <= x_min_ok - 1.0 || x >= x_max_ok + 1.0)) break;

        const double theta_rms = HighlandThetaRMS(T_MeV, ds_mm, X0_mm);
        ApplyMCS(ux, uy, uz, theta_rms, rng);
      }
      return n_deposited;
    }
  } // namespace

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
    else if(!NO_PrimaryIonization) {
      // Gas properties (20 C, 1 atm): ID=1 Ar/iC4H10 (90:10), ID=2 Ar/CO2/CF4 (45:15:40)
      const bool   is_ar_ic4  = (Get_Particle()->Get_ParticleID() == 1);
      const double rho_mg_cm3 = is_ar_ic4 ? 1.74   : 2.41;
      const double rho_g_cm3  = rho_mg_cm3 * 1.0e-3;
      const double Z_over_A   = is_ar_ic4 ? 0.464  : 0.475;
      const double I_MeV      = is_ar_ic4 ? 165e-6 : 129e-6;
      const double X0_mm      = is_ar_ic4 ? 1.08e5 : 4.77e4;
      const double w_ion_MeV  = is_ar_ic4 ? 25.0e-6 : 26.0e-6;

      // Muon unit direction from cathode (x0, y0, z1) to anode (x1, y1, z0)
      const double inv_len = (track_length_limit > 0.0) ? (1.0 / track_length_limit) : 1.0;
      const double mu_ux   = (x1 - x0) * inv_len;
      const double mu_uy   = (y1 - y0) * inv_len;
      const double mu_uz   = (z0 - z1) * inv_len;

      // Active readout X window (leave 1-strip margin for transverse diffusion)
      const int    n1_strip = geometry->Get_NumberOfStrip1();
      const double pitch1   = geometry->Get_Pitch1();
      const bool   clip_x   = (n1_strip > 4 && pitch1 > 0.0 && geometry->Get_Type() != 2);
      const double x_min_ok = (-0.5 * n1_strip + 0.5) * pitch1;
      const double x_max_ok = ( 0.5 * n1_strip - 2.0) * pitch1;

      while(true) {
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
	  const double c_ruth = is_ar_ic4 ? 0.1378 : 0.1351;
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
	  // Relativistic knock-on recoil kinematics around muon direction:
	  // cos(theta_0) = sqrt(T0 / (T0 + 2*m_e)) -> strongly transverse for keV delta rays.
	  const double e_delta_MeV = static_cast<double>(n_elec) * w_ion_MeV;
	  const double range_mm = (710.0 * std::pow(e_delta_MeV, 1.72) / rho_mg_cm3) * 10.0; // cm -> mm
	  const double cos_th0 = std::sqrt(e_delta_MeV / (e_delta_MeV + 2.0 * kElectronMassMeV));
	  const double phi0    = r_delta.Uniform(0.0, TMath::TwoPi());
	  double ux = mu_ux, uy = mu_uy, uz = mu_uz;
	  RotateDirection(ux, uy, uz, cos_th0, phi0);

	  if(range_mm > 0.15){
	    // Step-by-step 3D propagation with Bethe-Bloch dE/ds + Highland MCS for energetic delta rays
	    const int max_e = std::max(n_elec, Delta_Ray_Max_Elec);
	    totalnumberofsecondary += PropagateDeltaRay3D(
	        x, y, z_primary, ux, uy, uz, e_delta_MeV, z0, z1, time,
	        rho_g_cm3, Z_over_A, I_MeV, X0_mm, w_ion_MeV,
	        clip_x, x_min_ok, x_max_ok, max_e, r_delta, primi);
	  } else {
	    // Fast analytical Bragg-curve chord for short-range (< 0.15 mm) keV electrons
	    // with effective half-range MCS deflection.
	    const double theta_mcs = std::min(1.5, HighlandThetaRMS(e_delta_MeV, 0.5 * range_mm, X0_mm));
	    ApplyMCS(ux, uy, uz, theta_mcs, r_delta);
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

      // Cathode-extracted delta rays (1.6 mm FR4 + 15 um Cu, calibrated in ExternalSim/20261215_R2_delta_rays).
      // Scales gently with 1/|cos(theta_mu)| for inclined tracks.
      if(Enable_Delta_Rays && Enable_Cathode_Delta_Rays && Cathode_Delta_Prob > 0.0){
	const double p_cath = std::min(0.5, Cathode_Delta_Prob / std::max(0.2, std::abs(mu_uz)));
	if(r_delta.Uniform(0.0, 1.0) < p_cath){
	  const double T_exit_MeV = SampleCathodeDeltaEnergyMeV(r_delta);
	  // Exit polar distribution p(cos_theta) ~ cos^1.6(theta) around muon direction
	  const double cos_exit = std::pow(r_delta.Uniform(0.0, 1.0), 1.0 / 2.6);
	  const double phi_exit = r_delta.Uniform(0.0, TMath::TwoPi());
	  double ux = mu_ux, uy = mu_uy, uz = mu_uz;
	  RotateDirection(ux, uy, uz, cos_exit, phi_exit);
	  if(uz >= -0.01){
	    uz = -std::abs(uz) - 0.01;
	    const double inv_u = 1.0 / std::sqrt(ux * ux + uy * uy + uz * uz);
	    ux *= inv_u; uy *= inv_u; uz *= inv_u;
	  }
	  const int n_dep = PropagateDeltaRay3D(
	      x0, y0, z1 - 1.0e-4, ux, uy, uz, T_exit_MeV, z0, z1, time,
	      rho_g_cm3, Z_over_A, I_MeV, X0_mm, w_ion_MeV,
	      clip_x, x_min_ok, x_max_ok, Delta_Ray_Max_Elec, r_delta, primi);
	  if(n_dep > 0){
	    totalnumberofprimary++;
	    totalnumberofsecondary += n_dep;
	  }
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


