#ifndef Resistive_h
#define Resistive_h
#include "Common/Common.h"
#include "Geometry/Geometry.h"
#include "Readout/Readout.h"
#include "Common/Position.h"
#include "Common/Secondary.h"
#include <cmath>
#include <iostream>
#include <fstream>
using namespace std;
// XYZ are refered to the detector frame where the anode is on the XY plane and the electrinc drift field is along the Z direction
namespace PARSIFAL2{
  class Resistive{
  public:
    //Constructur                                                                                                                                                                                      
    Resistive(int setup, Geometry* geo, Readout* read);
    // Destructor
    ~Resistive() { delete r; };
    //Function                                                                                                                                                                                         
    bool               Get_PrintInfo     () {return PrintInfo;};
    bool               Get_PrintNTuple   () {return PrintNTuple;};
    Position*          Get_FinalPosition (Position* pos_init);
    vector<Secondary*> Diffusion         (vector<Secondary*> pre_resistive);
    void               Resist            ();
    void               Set_TauResist     (double io){tau = io; kernel_cache_valid = false;};
    void               Set_Sigma0Resist  (double io){sigma0 = io; kernel_cache_valid = false;};

    //Function Get
    double    Get_Diff_X        (double x);
    double    Get_Diff_Y        (double y);
    double    Get_Diff_T        (double t);
  private:
    //Variables
    bool      PrintInfo;
    bool      PrintNTuple;
    int       Setup;
    Geometry *geometry;
    Readout  *readout;
    TRandom3 *r;
    double sigma_res_diff;
    double sigma0;
    double tau;
    bool skip_resistive;
    // Cached precomputed resistive charge-sharing tables (built once per run per view)
    bool kernel_cache_valid = false;
    double cached_pitch_x = -1.0;
    double cached_pitch_y = -1.0;
    int cached_n_sub = 0;
    std::vector<double> cached_kernel_x;
    std::vector<double> cached_kernel_y;
    std::vector<double> BuildRieglerKernelTable(double pitch, int n_strip_max, int max_dt, int n_sub) const;
    // Temporal diffusion width sigma_res(t, t0) [mm]
    double sigma_res(double t, double t0) const {
      const double dt = t - t0;
      if(dt <= 0.0) return 0.0;
      if(Resistive_Model == 2){
        // Pure Dixit 2D RC dispersion (Dixit & Rankin 2006, Eq. 2-3): sigma(t) = sqrt(2 * h * dt)
        return std::sqrt(2.0 * sigma0 * sigma0 * dt / tau);
      }
      // T2K+shepherd resistive diffusion (used by STD and Lorentz)
      const double t_ion_tail = 50.0;
      if(dt < t_ion_tail) return std::sqrt((2.0 / 3.0) * sigma0 * sigma0 * dt / tau);
      return std::sqrt((2.0 / 3.0) * sigma0 * sigma0 * (2.0 * dt + std::sqrt(dt * (dt - t_ion_tail)) - t_ion_tail) / tau);
    }

    // Exact odd spatial cumulative integral F_spatial(r, s) = int_0^r rho(x; s) dx in [-0.5, +0.5].
    // Guarantees left-right symmetry F(-r) = -F(r) and exact charge conservation F(+inf) - F(-inf) = 1.
    double F_spatial(double r, double s) const {
      if(Resistive_Model == 2){
        // Two-scale Dixit 2D RC dispersion with prompt electrostatic width d = sigma0:
        //   slow local RC mode (weight 1 - alpha): var = d^2 + s^2
        //   fast capacitive/inter-strip RC mode (weight alpha): var = d^2 + kappa * s^2
        // Closed-form, strictly monotonic on strip 0, exact odd symmetry and charge conservation.
        const double d = sigma0;
        if(d <= 0.0 && s <= 0.0) return (r > 0.0) ? 0.5 : ((r < 0.0) ? -0.5 : 0.0);
        const double alpha = Res_Alpha;
        const double kappa = Res_Kappa;
        const double s1 = std::sqrt(d * d + s * s);
        if(Res_Prompt_D > 0.0){
          // Hybrid Riegler prompt electrostatic Lorentzian (width Res_Prompt_D) + slow local Dixit RC (Gaussian)
          const double s2 = std::sqrt(Res_Prompt_D * Res_Prompt_D + kappa * s * s);
          return (1.0 - alpha) * 0.5 * TMath::Erf(r / (TMath::Sqrt2() * s1))
               + alpha         * (std::atan(r / s2) / TMath::Pi());
        }
        const double s2 = std::sqrt(d * d + kappa * s * s);
        return (1.0 - alpha) * 0.5 * TMath::Erf(r / (TMath::Sqrt2() * s1))
             + alpha         * 0.5 * TMath::Erf(r / (TMath::Sqrt2() * s2));
      }
      if(s <= 0.0) return (r > 0.0) ? 0.5 : ((r < 0.0) ? -0.5 : 0.0);
      if(Resistive_Model == 1){
        // Lorentzian / Cauchy profile: rho(r; s) = (1/pi) * s / (r^2 + s^2)
        return std::atan(r / s) / TMath::Pi();
      }
      // STD Gaussian spatial profile (Model 0)
      return 0.5 * TMath::Erf(r / (TMath::Sqrt2() * s));
    }

    // Strip-integrated charge on strip_step at time t for a source offset dx_offset within the source strip
    double Q_t(double pitch, int strip_step, double t0, double t, double q, double dx_offset = 0.0) const {
      if(t < t0) return 0.0;
      const double xL = (-0.5 + strip_step) * pitch - dx_offset;
      const double xR = ( 0.5 + strip_step) * pitch - dx_offset;
      if(t == t0){
        // Model 2 (Two-Scale Dixit) includes prompt electrostatic induction at t == t0 (width sigma0)
        if(Resistive_Model == 2) return q * (F_spatial(xR, 0.0) - F_spatial(xL, 0.0));
        // Other models have zero width at t == t0: all charge sits on the central strip
        return (strip_step == 0) ? q : 0.0;
      }
      const double sr = sigma_res(t, t0);
      return q * (F_spatial(xR, sr) - F_spatial(xL, sr));
    }

    
    //Function Set                                                                                                                                                                                     
    void      Set_PrintInfo     (bool io) {PrintInfo=io;};
    void      Set_PrintNTuple   (bool io) {PrintNTuple=io;};
    void      Set_Setup         (int io)  {Setup=io;};
    //Function Get                                                                                                                                                                                     
    double    Get_Setup         ()        {return Setup;}
    //double    Get_Diff_X        (double x);
    //double    Get_Diff_Y        (double y);
    double    Get_Diff_Z        (double z);
  };
}
#endif


