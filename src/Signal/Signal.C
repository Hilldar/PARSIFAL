#include <algorithm>
#include <cmath>
#include <numeric>
#include <omp.h>
#include "Signal/Signal.h"
namespace PARSIFAL2{
  namespace {
    // Snap (x, y) [mm] to the nearest lattice center of a 2D hexagonal micro-well foil of spacing pitch [mm].
    inline void SnapToHexMicroWell(double& x, double& y, double pitch) {
      constexpr double kSqrt3 = 1.7320508075688772935;
      const double dy_row = kSqrt3 * pitch;
      const double xa = pitch  * std::round(x / pitch);
      const double ya = dy_row * std::round(y / dy_row);
      const double da2 = (x - xa) * (x - xa) + (y - ya) * (y - ya);
      const double xb = pitch  * (std::round(x / pitch  - 0.5) + 0.5);
      const double yb = dy_row * (std::round(y / dy_row - 0.5) + 0.5);
      const double db2 = (x - xb) * (x - xb) + (y - yb) * (y - yb);
      if (db2 < da2) {
        x = xb;
        y = yb;
      } else {
        x = xa;
        y = ya;
      }
    }
  } // anonymous namespace

  Signal::Signal(int setup, int electronics, bool MagField, Geometry *geo):
    setup(setup)
  {
    gain    = new DetectorGain(setup, MagField);
    drift   = new ElectronDrift(setup, MagField, geo);
    reado   = new Readout(setup,electronics,geo);
    resisto = new Resistive(setup,geo,reado);
  };
  Signal::~Signal(){
    delete gain;                                                                                                                        
    delete drift;
    delete resisto;
    delete reado;
  };

  vector<ElectronicChannel*> Signal::Generate_Signal(vector<Primary*> primary){ 
    int tot_gained = 0;
    int gain_speedup = 100;//1000; //3:1000 (top)  . 4:100 (nice). 5:10000 (approximate) . 6:100000 (no)
    if(NO_Gain) gain_speedup = 1;
    if(Fix_Gain) gain_speedup = FIX_GAIN;
    if(primary.empty()){
      Set_Total_Electron_Gained(0);
      return reado->Read();
    }
    // Optional dynamic 2D local DLC self-charging buffer for u-RWELL (active when --fe-coupling 1 & --dlc-self-charging 1)
    const bool use_dlc_selfchg = (setup == 1 && Enable_FE_Coupling && Enable_DLC_SelfCharging &&
                                  !NO_Gain && !Fix_Gain && !NO_Resistive && Resistive_sq_MOhm > 0.0);
    struct UwellAvalanche {
      double x, y, t;
      int    view; // 0 = 2D shared (X+Y), Xview, or Yview
      int    gain0;
    };
    std::vector<UwellAvalanche> uwell_avals;
    if(use_dlc_selfchg) uwell_avals.reserve(128);

    //#pragma omp parallel for
    for(size_t iprimi=0;iprimi<primary.size();iprimi++){ //loop on the primary electron clusters 
      for(int iele=0; iele<primary.at(iprimi)->Get_NumberOfSecondary();iele++){ //loop on the electrons inside the primary clusters
	int gain_this = gain->Get_Gain();
	// Skip electrons lost to collection efficiency
	if(gain_this <= 0) continue;

	// triple-GEM
	if(setup==0){
	  const int n_macro = gain_this / gain_speedup;
	  const int rem = gain_this % gain_speedup;
	  const int n_steps = n_macro + (rem > 0 ? 1 : 0);
	  tot_gained += gain_this;
	  for(int igain=0; igain<n_steps; igain++){ // loop on the gained macro-electrons via amplification
	    const int weight = (igain < n_macro) ? gain_speedup : rem;
	    int view = reado->Define_View();
	    double z    = primary.at(iprimi)->Get_Position().Get_Z();
	    double time = primary.at(iprimi)->Get_Position().Get_T();
	    time += drift->Get_Drift_T(z);
	    time += resisto->Get_Diff_T(z);
	    if(view == Xview) {
	      double x = primary.at(iprimi)->Get_Position().Get_X();
	      x += drift->Get_Drift_X(z);
	      //x += resisto->Get_Diff_X(x); //old resistive approach
	      reado->Induce_on_channel(Xview,x,time,weight);
	    }
	    else if(view == Yview) {
	      double y = primary.at(iprimi)->Get_Position().Get_Y();
	      y += drift->Get_Drift_Y(z);
	      //y += resisto->Get_Diff_Y(y); //old resistive approach
	      reado->Induce_on_channel(Yview,y,time,weight);
	    }
	    else cout<<"Error in Signal::Generate_Signal --> no induction defined for this Readout type \n";
	  } //end loop on gained electrons after amplification	  
	} //end triple-GEM

	// µ-RWELL
	else if(setup==1){
	  double z    = primary.at(iprimi)->Get_Position().Get_Z();
	  double time = primary.at(iprimi)->Get_Position().Get_T();
	  time += drift->Get_Drift_T(z);
	  time += resisto->Get_Diff_T(z);
	  const int n_views = reado->Get_Geometry()->Get_NumberOfView();
	  const double cs = reado->Get_Geometry()->Get_ChargeSharing();
	  if(n_views == 2 && cs > 0.0){
	    // 2D capacitive charge sharing: induce simultaneously on X and Y strips
	    const int w_y = static_cast<int>(std::llround(gain_this * (cs / (1.0 + cs))));
	    const int w_x = gain_this - w_y;
	    double x = (w_x > 0 || MicroWell_Pitch_mm > 0.0 || use_dlc_selfchg)
	                 ? (primary.at(iprimi)->Get_Position().Get_X() + drift->Get_Drift_X(z)) : 0.0;
	    double y = (w_y > 0 || MicroWell_Pitch_mm > 0.0 || use_dlc_selfchg)
	                 ? (primary.at(iprimi)->Get_Position().Get_Y() + drift->Get_Drift_Y(z)) : 0.0;
	    if(MicroWell_Pitch_mm > 0.0){
	      SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	    }
	    if(use_dlc_selfchg){
	      uwell_avals.push_back({x, y, time, 0, gain_this});
	    } else {
	      tot_gained += gain_this;
	      if(w_x > 0) reado->Induce_on_channel(Xview,x,time,w_x);
	      if(w_y > 0) reado->Induce_on_channel(Yview,y,time,w_y);
	    }
	  }
	  else{
	    int view = reado->Define_View();
	    if(view == Xview) {
	      double x = primary.at(iprimi)->Get_Position().Get_X();
	      x += drift->Get_Drift_X(z);
	      double y = (MicroWell_Pitch_mm > 0.0 || use_dlc_selfchg)
	                   ? (primary.at(iprimi)->Get_Position().Get_Y() + drift->Get_Drift_Y(z)) : 0.0;
	      if(MicroWell_Pitch_mm > 0.0){
	        SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	      }
	      if(use_dlc_selfchg){
	        uwell_avals.push_back({x, y, time, Xview, gain_this});
	      } else {
	        tot_gained += gain_this;
	        reado->Induce_on_channel(Xview,x,time,gain_this);
	      }
	    }
	    else if(view == Yview) {
	      double y = primary.at(iprimi)->Get_Position().Get_Y();
	      y += drift->Get_Drift_Y(z);
	      double x = (MicroWell_Pitch_mm > 0.0 || use_dlc_selfchg)
	                   ? (primary.at(iprimi)->Get_Position().Get_X() + drift->Get_Drift_X(z)) : 0.0;
	      if(MicroWell_Pitch_mm > 0.0){
	        SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	      }
	      if(use_dlc_selfchg){
	        uwell_avals.push_back({x, y, time, Yview, gain_this});
	      } else {
	        tot_gained += gain_this;
	        reado->Induce_on_channel(Yview,y,time,gain_this);
	      }
	    }
	    else cout<<"Error in Signal::Generate_Signal --> no induction defined for this Readout type \n";
	  }
	} //end µ-RWELL
	
      } //end loop on electrons in the primary cluster
    } //end loop on primary clusters

    // Apply zero-free-parameter 2D diffusive DLC spot self-charging during drift
    if(use_dlc_selfchg && !uwell_avals.empty()){
      const size_t n_av = uwell_avals.size();
      std::vector<size_t> ord(n_av);
      std::iota(ord.begin(), ord.end(), 0);
      std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b){
        return uwell_avals[a].t < uwell_avals[b].t;
      });

      const double pitch_mm = std::max(0.05, reado->Get_Geometry()->Get_Pitch1());
      const double w_mm     = Get_Effective_Strip_Width_mm(pitch_mm);
      const double g_frac   = std::clamp(1.0 - w_mm / pitch_mm, 0.0, 0.95);
      const double f_cdlc   = Enable_FR4_Underpass ? std::max(0.25, 1.0 - 0.37 * g_frac) : 1.0;
      const double d1_mm    = std::max(1e-4, Resistive_d1_mm);
      const double d2_mm    = std::max(1e-4, Resistive_d2_mm);
      constexpr double eps0_fF_mm = 8.854187817; // fF / mm
      const double c_dlc_fF_mm2   = f_cdlc * ((Resistive_eps_r1 * eps0_fF_mm) / d1_mm +
                                              (std::max(1.0, Resistive_eps_r2) * eps0_fF_mm) / d2_mm);
      const double D_res_mm2_ns   = 1.0 / (std::max(1e-6, Resistive_sq_MOhm) * c_dlc_fF_mm2);
      constexpr double r0_sq_mm2  = 0.025 * 0.025; // 25 um avalanche footprint radius inside 50-70 um micro-well
      constexpr double beta_v     = 0.02174;       // Townsend gain slope d(ln G)/dV [1/V] in Ar/CO2/CF4
      constexpr double two_pi     = 6.283185307179586;

      std::vector<double> q_sc_fC(n_av, 0.0);
      const double cs = reado->Get_Geometry()->Get_ChargeSharing();
      for(size_t ii = 0; ii < n_av; ii++){
        const auto& ai = uwell_avals[ord[ii]];
        double v_local = 0.0;
        for(size_t jj = 0; jj < ii; jj++){
          const auto& aj = uwell_avals[ord[jj]];
          const double dt_ns = std::max(0.0, ai.t - aj.t);
          const double dx = ai.x - aj.x;
          const double dy = ai.y - aj.y;
          const double s2 = r0_sq_mm2 + 2.0 * D_res_mm2_ns * dt_ns;
          const double dr2 = dx * dx + dy * dy;
          if(dr2 < 18.0 * s2){
            v_local += (q_sc_fC[jj] / (two_pi * c_dlc_fF_mm2 * s2)) * std::exp(-0.5 * dr2 / s2);
          }
        }
        const double supp = std::exp(-beta_v * v_local);
        const int g_eff = std::max(1, static_cast<int>(std::llround(ai.gain0 * supp)));
        q_sc_fC[ii] = g_eff * ele_to_fC;
        tot_gained += g_eff;
        if(ai.view == 0){
          const int w_y = static_cast<int>(std::llround(g_eff * (cs / (1.0 + cs))));
          const int w_x = g_eff - w_y;
          if(w_x > 0) reado->Induce_on_channel(Xview, ai.x, ai.t, w_x);
          if(w_y > 0) reado->Induce_on_channel(Yview, ai.y, ai.t, w_y);
        } else if(ai.view == Xview){
          reado->Induce_on_channel(Xview, ai.x, ai.t, g_eff);
        } else if(ai.view == Yview){
          reado->Induce_on_channel(Yview, ai.y, ai.t, g_eff);
        }
      }
    }
    Set_Total_Electron_Gained(tot_gained);
    reado->Integrate_Charge();
    resisto->Resist();
    return reado->Read();
  };

  vector<ElectronicChannel*> Signal::Get_Channels(){
    return reado->Get_Channels();
  }
  
}//end namespace
