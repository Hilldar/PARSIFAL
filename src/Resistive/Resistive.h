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
    bool skip_resistive;
    // Cached precomputed resistive charge-sharing tables (built once per run per view)
    bool kernel_cache_valid = false;
    double cached_pitch_x = -1.0;
    double cached_pitch_y = -1.0;
    int cached_n_sub = 0;
    int cached_n_strip = 0;
    double cached_rsq = -1.0;
    double cached_d1 = -1.0;
    double cached_eps_r1 = -1.0;
    double cached_hq = -1.0;
    double cached_d2 = -1.0;
    double cached_eps_r2 = -1.0;
    bool cached_fe_coupling = false;
    bool cached_fr4_underpass = true;
    std::vector<double> cached_kernel_x;
    std::vector<double> cached_kernel_y;
    std::vector<double> BuildRieglerKernelTable(double pitch, int n_strip_max, int max_dt, int n_sub) const;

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


