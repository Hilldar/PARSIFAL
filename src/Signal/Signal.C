#include <cmath>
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
	  tot_gained += gain_this;
	  const int n_views = reado->Get_Geometry()->Get_NumberOfView();
	  const double cs = reado->Get_Geometry()->Get_ChargeSharing();
	  if(n_views == 2 && cs > 0.0){
	    // 2D capacitive charge sharing: induce simultaneously on X and Y strips
	    const int w_y = static_cast<int>(std::llround(gain_this * (cs / (1.0 + cs))));
	    const int w_x = gain_this - w_y;
	    double x = (w_x > 0 || MicroWell_Pitch_mm > 0.0)
	                 ? (primary.at(iprimi)->Get_Position().Get_X() + drift->Get_Drift_X(z)) : 0.0;
	    double y = (w_y > 0 || MicroWell_Pitch_mm > 0.0)
	                 ? (primary.at(iprimi)->Get_Position().Get_Y() + drift->Get_Drift_Y(z)) : 0.0;
	    if(MicroWell_Pitch_mm > 0.0){
	      SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	    }
	    if(w_x > 0) reado->Induce_on_channel(Xview,x,time,w_x);
	    if(w_y > 0) reado->Induce_on_channel(Yview,y,time,w_y);
	  }
	  else{
	    int view = reado->Define_View();
	    if(view == Xview) {
	      double x = primary.at(iprimi)->Get_Position().Get_X();
	      x += drift->Get_Drift_X(z);
	      if(MicroWell_Pitch_mm > 0.0){
	        double y = primary.at(iprimi)->Get_Position().Get_Y() + drift->Get_Drift_Y(z);
	        SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	      }
	      //x += resisto->Get_Diff_X(x); //old resistive approach
	      reado->Induce_on_channel(Xview,x,time,gain_this);
	    }
	    else if(view == Yview) {
	      double y = primary.at(iprimi)->Get_Position().Get_Y();
	      y += drift->Get_Drift_Y(z);
	      if(MicroWell_Pitch_mm > 0.0){
	        double x = primary.at(iprimi)->Get_Position().Get_X() + drift->Get_Drift_X(z);
	        SnapToHexMicroWell(x, y, MicroWell_Pitch_mm);
	      }
	      //y += resisto->Get_Diff_Y(y); //old resistive approach
	      reado->Induce_on_channel(Yview,y,time,gain_this);
	    }
	    else cout<<"Error in Signal::Generate_Signal --> no induction defined for this Readout type \n";
	  }
	} //end µ-RWELL
	
      } //end loop on electrons in the primary cluster
    } //end loop on primary clusters
    Set_Total_Electron_Gained(tot_gained);
    reado->Integrate_Charge();
    resisto->Resist();
    return reado->Read();
  };

  vector<ElectronicChannel*> Signal::Get_Channels(){
    return reado->Get_Channels();
  }
  
}//end namespace
