// Class to contain all relevant kinematic quantities. 
// (e.g. angles, momenta, helicity info)
//
// Full kinematics of the process are entirely determiend by the masses of all particles:
// mB - beam mass 
// mT - target (baryon) mass
// mX - produced meson mass
// mR - recoil baryon mass
//
// As well as quantum numbers of the final states
// All of these are allowed to float with which combinations are allowed handled by individual amplitudes
// 
// --------------------------------------------------------------------------------
// Author:       Daniel Winney (2020)
// Affiliation:  Joint Physics Analysis Center (JPAC)
// Email:        dwinney@iu.edu
// --------------------------------------------------------------------------------

#ifndef KINEMATICS_HPP
#define KINEMATICS_HPP

#include "jpacUtils/pdg.hpp"
#include "jpacUtils/math.hpp"
#include "key.hpp"
#include "utilities.hpp"

#include "TMath.h"

#include <array>
#include <vector>
#include <string>
#include <cmath>
#include <memory>


namespace jpacPhoto
{
    using namespace jpacUtils;
    using jpacUtils::complex;
    
    // ---------------------------------------------------------------------------
    // Frame conversion methods (specifically for photoproduction)

    // Photon lab energy
    double E_beam(double W);
    // Center of mass energy given beam energy
    double W_cm(double egam);
    // Center of mass energy given beam energy
    double s_cm(double egam);

    // Kinematic function for 2->2 scattering (see eq. 5.23 in Byckling & Kajantie)
    double G(double x, double y, double z, double u, double v, double w);

    // ---------------------------------------------------------------------------
    // The reaction kinematics object is intended to have all relevant kinematic quantities
    // forthe reaction. Here you'll find the momenta and energies of all particles, angles,
    // invariant, etc.
    //
    // These are the basis for more complicated structures such as covariants or the
    // amplitudes themselves
    // ---------------------------------------------------------------------------
    
    // ------------------------------------------------------------------------------
    // Things related to helicities

    // Each amplitude needs to be able to tell which frame its helicities are defined in
    enum helicity_frame : uint { HELICITY_ERROR, HELICITY_INDEPENDENT, S_CHANNEL, T_CHANNEL, U_CHANNEL };

    // Output a string of a given helicity set in format e.g. {+,+,+,+}
    std::string print_helicities(std::array<int,4> lam);

    // Generate a vector containing all the helicity combinations
    std::vector<std::array<int, 4>> get_helicities(int mJ, int bJ, bool is_massless = true);

    // Given a set of helicities, find its helicity index
    uint find_helicity(std::array<int, 4> helicities, int mj, int bj, bool is_massless = true);

    // ------------------------------------------------------------------------------
    // Quantum number combinations

    enum quantum_numbers : uint { PARTICLE_ERROR, ANY, 
                           SCALAR, PSEUDOSCALAR, VECTOR, AXIALVECTOR, TENSOR, AXIALTENSOR,
                           HALFPLUS, HALFMINUS, THREEPLUS, THREEMINUS };

    // Forward declaration so we can rename ptr to kinematics as just kinematics
    // WE do this because we basically never want to work with a raw instance, but pass around a pointer
    class raw_kinematics;
    using kinematics = std::shared_ptr<jpacPhoto::raw_kinematics>;

    // With array<double,4> this specifies all four masses in order
    // {beam, target, produced, recoil}
    inline kinematics new_kinematics(double m1, double m2, double m3, double m4)
    {
        std::array<double,4> m = {m1, m2, m3, m4};
        return std::make_shared<raw_kinematics>(key(), m);
    };
    
    // // If only size 2 array is passes this specifies final state
    // // and initial state is assumed to be photon + proton
    inline kinematics new_kinematics(double m1, double m2 = M_PROTON)
    {
        std::array<double,4> m = {0., M_PROTON, m1, m2};
        return std::make_shared<raw_kinematics>(key(), m);
    };

    class raw_kinematics
    {
        public: 

        // -----------------------------------------------------------------------
        // Only constructor requires the masses struct which is private
        // This is to prevent raw_kinematics objects from being created on the stack
        // We only want kinematics pointer objects to exist.

        raw_kinematics(key k, std::array<double,4> m)
        : _mB(m[0]), _mB2(m[0]*m[0]), _photon(!(m[0]>EPS)),
          _mT(m[1]), _mT2(m[1]*m[1]), 
          _mX(m[2]), _mX2(m[2]*m[2]),
          _mR(m[3]), _mR2(m[3]*m[3])
        {};

        // Delete copy and move operators so this is only passable by pointer
        raw_kinematics(const raw_kinematics&) = delete;
        const raw_kinematics &operator = (const raw_kinematics &) = delete;

        // The real "constructor" should be this factory method here.
        // This outputs shared_pointer objects which then are passed around

        // -----------------------------------------------------------------------
        // Accessors and setters for masses 

        inline double Wth(){ return (_mX + _mR); };   // square root of the threshold
        inline double sth(){ return Wth() * Wth(); }; // final state threshold

        inline double threshold()      { return std::norm(_mX + _mR); };
        inline double pseudothreshold(){ return std::norm(_mX - _mR); };

        // Assessor functions for masses
        inline double get_meson_mass() { return _mX; };
        inline double get_recoil_mass(){ return _mR; };
        inline double get_target_mass(){ return _mT; };
        inline double get_beam_mass()  { return _mB; };
        
        // Setters for masses
        inline void set_meson_mass(double x) { _mX = x; _mX2 = x*x; };
        inline void set_target_mass(double x){ _mT = x; _mT2 = x*x; };
        inline void set_recoil_mass(double x){ _mR = x; _mR2 = x*x; };
        inline void set_beam_mass(double x)  { _mB = x; _mB2 = x*x; };

        // Get whether current kinematics has photon beam
        inline bool is_photon() { return _photon;  };
        inline bool is_virtual(){ return _virtual; };
        inline void set_Q2(double x)
        {
            if (!is_photon()) 
            {
                warning("kinematics - call to set_Q2() without initializing a photon beam first!");
            }

            _virtual = true; 
            set_beam_mass(x);
        };

        // ---------------------------------------------------------------------------
        // Quantum numbers of produced meson. 
        
        inline std::array<int,2> get_meson_JP(){ return _mjp; };
        quantum_numbers get_meson();

        inline void set_meson_JP(int J, int P)
        { 
            _mjp = {J, P};
            _helicities = get_helicities(J, get_baryon_JP()[0], _photon);
            _nAmps = _helicities.size();
        };
        inline void set_meson_JP(std::array<int,2> jp){ set_meson_JP(jp[0], jp[1]); };
        void set_meson_JP(quantum_numbers x);
        
        // ---------------------------------------------------------------------------
        // Quantum numbers of produced baryon.
        // The baryon spin (and only this quantity) is multiplied by 2 to be saves as an int

        inline std::array<int,2> get_baryon_JP(){ return _bjp; };
        quantum_numbers get_baryon();


        inline void set_baryon_JP(int J, int P)
        { 
            _bjp = {J, P};
            _helicities = get_helicities(get_meson_JP()[0], J, _photon);
            _nAmps = _helicities.size();
        };
        inline void set_baryon_JP(std::array<int,2> jp){ set_baryon_JP(jp[0], jp[1]); };
        void set_baryon_JP(quantum_numbers x);

        // ---------------------------------------------------------------------------
        // Accessing the helicity combinations 
        inline int N_amps(){ return _nAmps; };
        inline int helicity_index(std::array<int,4> hel){ return find_helicity(hel, _mjp[0], _bjp[0], _photon); };
        std::array<int, 4> helicities(int i);
        inline std::vector<std::array<int,4>> helicities(){ return _helicities; };

        //--------------------------------------------------------------------------
        // Other quantities

        // Moduli of the initial and final state 3-momenta.
        double initial_momentum(double s);
        double final_momentum(double s);

        // Two-body phase space of final state
        inline double phase_space(double s){ return final_momentum(s)/8/PI/sqrt(s); };

        // Energies of all the particles
        double beam_energy(double s);
        double target_energy(double s);
        double meson_energy(double s);
        double recoil_energy(double s);

        // Get s-channel scattering angle from invariants
        double z_s(double s, double t);

        // Scattering angle in the s-channel
        // Use TMath::ACos instead of std::acos because its safer at the end points
        double theta_s(double s, double t);

        // Invariant variables
        double t_man(double s, double theta);
        double u_man(double s, double theta);

        // Bound of cross-variables
        double t_min(double s){ return t_man(s, 0.); };
        double t_max(double s){ return t_man(s, PI); };
        double u_min(double s){ return u_man(s, PI); };
        double u_max(double s){ return u_man(s, 0.); };

        // Scattering angles in t and u channel frames
        double z_t(double s, double theta);
        double z_u(double s, double theta);

        // modulous of 3-momenta in t-channel frame
        complex initial_momentum_tframe(double t);
        complex final_momentum_tframe(double t);
       
        // Intrisnic parity obeyed by helicity amplitude 
        // This depends on which scattering chan we look at and quantum numbers of all particles
        int intrinsic_parity(helicity_frame channel);

        // Phase relating lambda_gamma = +1 and lambda_gamma = -1 amplitudes 
        // Depends on the channel with respect to which the helicities are defined
        int parity_phase(std::array<int, 4> helicities, helicity_frame channel);
        inline int parity_phase(int i, helicity_frame channel)
        {
            return parity_phase(_helicities[i], channel);
        };

        // Wigner rotation angle connecting helicity and gottfried-jackson frames 
        double mH_to_GJ_angle(double s, double t);
        double bH_to_GJ_angle(double s, double t);

        // Lorentz invariant kibble polynomial
        inline double kibble(double s, double t){ return - G(s, t, _mR*_mR, _mB*_mB, _mT*_mT, _mX*_mX); };

        // -----------------------------------------------------------------------
        private:

        // Masses
        double _mB = 0.,       _mB2 = 0.;                 // mass and mass squared of the "beam" 
        double _mX = 0.,       _mX2 = 0.;                 // mass and mass squared of the produced particle
        double _mT = M_PROTON, _mT2 = M_PROTON*M_PROTON;  // mass of the target, assumed to be proton unless overriden
        double _mR = M_PROTON, _mR2 = M_PROTON*M_PROTON;  // mass of the recoil baryon, assumed to be proton unless overriden

        // Masses are private to prevent them from being changed mid calculation 
        // Instead should be manipulated with public accessor and settor above
        bool _photon = true, _virtual = false;    // whether we have a photon and if its virtual

        // Quantum numbers of final state meson and baryon 
        std::array<int,2> _mjp{{1,1}};
        std::array<int,2> _bjp{{1,1}}; // Baryon is multiplied by two (J,P) = (1,1) -> 1/2+

        // Helicity configurations
        // Defaults to spin-1 meson, spin-1/2 baryon
        // Beam [0], Target [1], Produced Meson [2], Recoil Baryon [3]
        int _nAmps = 24; 
        std::vector< std::array<int, 4> > _helicities = get_helicities(1, 1);
    };
};

#endif
