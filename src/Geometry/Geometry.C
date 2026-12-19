#include "Geometry/Geometry.h"
#include "Common/Common.h"
#include <algorithm>
#include <cmath>
using namespace std;
namespace PARSIFAL2{

  Geometry::Geometry(int type, int numberofview, double pitch1, double pitch2, int nstrip1, int nstrip2, double driftgap, double drifttotal, int charge_sharing):
    PrintInfo(true),
    PrintNTuple(PrintNTuple_Geo),
    Type(type),
    NumberOfView(numberofview),
    Pitch1(0),
    Pitch2(0),
    nStrip1(0),
    nStrip2(0),
    DriftGap(driftgap),
    DriftTotal(drifttotal),
    ChargeSharing(charge_sharing)
  {
    Set_Pitch1(pitch1);
    Set_Pitch2(pitch2);
    Set_NumberOfStrip1(nstrip1);
    Set_NumberOfStrip2(nstrip2);
    if(nStrip1!=0) Set_Min_X(-(nStrip1-2)*pitch1/2.);
    if(nStrip2!=0) Set_Min_Y(-(nStrip2-2)*pitch2/2.);
    if(nStrip1!=0) Set_Max_X( (nStrip1-2)*pitch1/2.);
    if(nStrip2!=0) Set_Max_Y( (nStrip2-2)*pitch2/2.);

    if(Get_PrintInfo()){
      cout<<"---- New Geometry ----"<<endl;
      cout<<"Number of view           : "<<Get_NumberOfView()<<endl;
      cout<<"Pitch 1° view            : "<<Get_Pitch1()<<" mm"<<endl;
      cout<<"Pitch 2° view            : "<<Get_Pitch2()<<" mm"<<endl;
      cout<<"Number of strips 1° view : "<<Get_NumberOfStrip1()<<endl;
      cout<<"Number of strips 2° view : "<<Get_NumberOfStrip2()<<endl;
      cout<<"Drift gap thickness      : "<<Get_DriftGap()<<" mm"<<endl;
      cout<<"Total gaps thickness     : "<<Get_DriftTotal()<<" mm"<<endl;
      cout<<"Charge Sharing           : "<<Get_ChargeSharing()<<endl;
      cout<<"X range                  : "<<Get_Min_X()<<" "<<Get_Max_X()<<endl;
      cout<<"Y range                  : "<<Get_Min_Y()<<" "<<Get_Max_Y()<<endl;
      cout<<"----------------------"<<endl;
    }
  };

  Geometry* Planar1D(double pitch1, int nstrip1, double driftgap, double drifttotal){
    Geometry *geo = new Geometry(type_X,1,pitch1,0,nstrip1,0,driftgap, drifttotal, 0);
    return geo;
  }
  Geometry* Planar2D(double pitch1, double pitch2, int nstrip1, int nstrip2, double driftgap, double drifttotal){
    Geometry *geo = new Geometry(type_XY,2,pitch1,pitch2,nstrip1,nstrip2,driftgap, drifttotal, 1);
    return geo;
  }
  Geometry* Planar1D(double pitch1, double driftgap){
    // Ensure at least 50 strips and at least 19.2 mm active width for fine-pitch setups,
    // and expand automatically at low DLC resistivity so resistive diffusion never clips at detector edges.
    int n_strips = 50;
    if(pitch1 > 0.0){
      int needed = static_cast<int>(std::ceil(19.2 / pitch1)) + 2;
      if(!NO_Resistive && Resistive_sq_MOhm > 0.0){
        constexpr double eps0 = 8.854187817e-6; // [ns / (Ohm * mm)]
        const double d1 = std::max(1e-4, Resistive_d1_mm);
        const double d2 = Enable_FE_Coupling ? std::max(1e-4, Resistive_d2_mm) : std::max(0.1, driftgap);
        const double eps2 = Enable_FE_Coupling ? std::max(1.0, Resistive_eps_r2) : 1.0;
        const double w_mm = Get_Effective_Strip_Width_mm(pitch1);
        const double g_frac = std::clamp(1.0 - w_mm / pitch1, 0.0, 0.95);
        const double f_cdlc = (Enable_FE_Coupling && Enable_FR4_Underpass)
                                ? std::max(0.25, 1.0 - 0.37 * g_frac)
                                : 1.0;
        const double c_dlc = f_cdlc * ((Resistive_eps_r1 * eps0) / d1 + (eps2 * eps0) / d2);
        const double sigma_max_mm = std::sqrt(2.0 * static_cast<double>(n_ns) / (Resistive_sq_MOhm * 1e6 * c_dlc));
        const int needed_res = 2 * (static_cast<int>(std::ceil((4.5 * sigma_max_mm) / pitch1)) + 2);
        if(needed_res > needed) needed = needed_res;
      }
      if(needed % 2 != 0) needed++;
      needed = std::min(needed, 200);
      if(needed > n_strips) n_strips = needed;
    }
    Geometry *geo = new Geometry(type_X,1,pitch1,0,n_strips,0,driftgap,driftgap, 0);
    return geo;
  }
  Geometry* Planar2D(double pitch1, double pitch2, double driftgap){
    Geometry *geo = new Geometry(type_XY,2,pitch1,pitch2,20,20,driftgap,driftgap,1);
    return geo;
  }
  Geometry* RPhi(double pitch, double driftgap){
    double r_in = 9.;
    int n_strip = 2*3.1415*r_in/pitch;
    Geometry *geo = new Geometry(type_RPhi,1,pitch,0,n_strip,0,driftgap, driftgap, 0);
    return geo;
  }

}

