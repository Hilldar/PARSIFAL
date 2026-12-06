#include "Particle/Particle.h"
#include <cmath>
using namespace std;
namespace PARSIFAL2{
  Particle::Particle(int particleID, Position *position, double angleXZ, double angleYZ, Geometry *geo):
  PrintInfo(true),
  PrintNTuple(PrintNTuple_Party),
  ParticleID(particleID),
  position(position),
  AngleXZ(angleXZ),
  AngleYZ(angleYZ),
  geometry(geo)
  {
    if(Get_ParticleID()==1){
      // Ar/iC4H10 (90:10) at 1.5 kV/cm, 1 mm of gas:
      // Monotonically decreasing cluster-size distribution from Fischle, Heintze & Schmidt
      // (NIM A 301, 1991), weighted by primary cluster fractions (72.25% Ar, 27.75% iC4H10)
      // with a smooth normalized power-law tail for k = 11..200.
      Set_MeanPrimary(3.60032);//(18.0016/5);
      const double pmf_low[10] = {
        0.676535, 0.147225, 0.060115, 0.032225, 0.020419,
        0.013974, 0.009584, 0.007351, 0.005545, 0.004428
      };
      double const_int_prob_electron_per_cluster[200];
      double sum_low = 0.0;
      for(int i = 0; i < 10; i++){
        sum_low += pmf_low[i];
        const_int_prob_electron_per_cluster[i] = sum_low;
      }
      const double rem_prob = 1.0 - sum_low;
      double tail_sum = 0.0;
      for(int k = 11; k <= 200; k++){
        tail_sum += std::pow(10.0 / static_cast<double>(k), 2.63);
      }
      double acc = sum_low;
      for(int k = 11; k <= 200; k++){
        acc += rem_prob * std::pow(10.0 / static_cast<double>(k), 2.63) / tail_sum;
        const_int_prob_electron_per_cluster[k - 1] = (k == 200 || acc > 1.0) ? 1.0 : acc;
      }
      Set_ProbabilitySecondary(const_int_prob_electron_per_cluster);
    }
    else if(Get_ParticleID()==2){
      //Valid for ArCO2CF4 45:15:40 at 0.5 kV/cm in 1mm of gas 
      Set_MeanPrimary(4.96); //(29.81/6);
      double const_int_prob_electron_per_cluster[200]={0.729205,0.856153,0.902242,0.923029,0.935444,0.943189,0.950713,0.957423,0.96316,0.967801,0.971469,0.97451,0.97705,0.979182,0.980687,0.981909,0.983038,0.983979,0.984731,0.985828,0.987083,0.987804,0.988807,0.989654,0.990437,0.991064,0.991754,0.992224,0.992757,0.993071,0.993635,0.993792,0.994231,0.994701,0.994921,0.995172,0.99536,0.995611,0.995861,0.996112,0.996332,0.996457,0.996677,0.996771,0.996833,0.996896,0.996959,0.997116,0.99721,0.99721,0.997304,0.997429,0.997429,0.997523,0.997711,0.997837,0.997868,0.997931,0.998056,0.998056,0.998119,0.99815,0.998213,0.998307,0.998338,0.99837,0.99837,0.998401,0.998401,0.998401,0.998432,0.998432,0.998432,0.998464,0.998464,0.998495,0.998495,0.998558,0.998558,0.998558,0.998558,0.998652,0.998652,0.998715,0.998715,0.998746,0.998746,0.998746,0.998746,0.998777,0.998809,0.998809,0.998809,0.998871,0.998934,0.998965,0.998965,0.998965,0.998965,0.999028,0.999059,0.999059,0.999059,0.999059,0.999059,0.999059,0.999059,0.999059,0.999059,0.999091,0.999122,0.999122,0.999122,0.999122,0.999122,0.999122,0.999153,0.999185,0.999185,0.999216,0.999216,0.999216,0.999216,0.999248,0.999248,0.999248,0.999248,0.999248,0.999279,0.99931,0.99931,0.99931,0.999342,0.999373,0.999373,0.999404,0.999404,0.999404,0.999436,0.999436,0.999467,0.99953,0.99953,0.99953,0.99953,0.999561,0.999561,0.999561,0.999561,0.999592,0.999592,0.999592,0.999592,0.999592,0.999592,0.999592,0.999624,0.999624,0.999655,0.999655,0.999655,0.999655,0.999655,0.999686,0.999686,0.999686,0.999686,0.999686,0.999686,0.999686,0.999686,0.999686,0.999718,0.999718,0.999718,0.999718,0.999718,0.999749,0.999781,0.999781,0.999781,0.999781,0.999781,0.999781,0.999781,0.999843,0.999875,0.999875,0.999875,0.999875,0.999906,0.999906,0.999937,0.999937,0.999937,0.999969,0.999969,1,1,1};
      Set_ProbabilitySecondary(const_int_prob_electron_per_cluster);
    }
    else{
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<> Check the particle ID <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      position->Set_Position(0,0,0,0);
      Set_AngleXZ(0);
      Set_AngleYZ(0);
    }
    if(Get_PrintInfo()){
      cout<<"---- New Particle ----"<<endl;
      cout<<"Particle ID          : "<<ParticleID<<endl;
      cout<<"Position X           : "<<position->Get_X()<<endl;
      cout<<"Position Y           : "<<position->Get_Y()<<endl;
      cout<<"Position Z           : "<<position->Get_Z()<<endl;
      cout<<"Position T           : "<<position->Get_T()<<endl;
      cout<<"Incident angleXZ     : "<<Get_AngleXZ()<<endl;
      cout<<"Incident angleYZ     : "<<Get_AngleYZ()<<endl;
      cout<<"Mean Primary in 1mm  : "<<Get_MeanPrimary()<<endl;
      cout<<"Secondary probability: "<<Get_ProbabilitySecondary(0)<<" "<<Get_ProbabilitySecondary(1)<<" "<<Get_ProbabilitySecondary(2)<<" ... etc"<<endl;
      cout<<"----------------------"<<endl;
    }
  };
  Particle* Particle1D(int particleID, double X, double angleXZ, Geometry *geo){
    Position *position = new Position(X,0,0,0);
    Particle *party = new Particle(particleID, position, angleXZ, 0, geo);
    return party;
  };
  Particle* Particle2D(int particleID, double X, double Y, double angleXZ, double angleYZ, Geometry *geo){
    Position *position = new Position(X,Y,0,0);
    Particle *party = new Particle(particleID, position, angleXZ, angleYZ, geo);
    return party;
  };
  Particle* Particle1D(int particleID, double angleXZ, Geometry *geo){
    Position *position = new Position(0,0,0,0);
    Particle *party = new Particle(particleID, position, angleXZ, 0, geo);
    return party;
  };
  Particle* Particle2D(int particleID, double angleXZ, double angleYZ, Geometry *geo){
    Position *position = new Position(0,0,0,0);
    Particle *party = new Particle(particleID, position, angleXZ, angleYZ, geo);
    return party;
  };
}

