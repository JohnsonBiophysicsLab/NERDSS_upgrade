/*! \file calculate_update_position_interface.cpp
 * ### Created on 02/28/2020 by Yiben Fu
 * ### Purpose: to calculate the new position after the translation and rotation on the sphere surface
 * ***
 *
 * ### Notes
 * ***
 *
 * ### TODO List
 * ***
 */
#include "reactions/association/functions_for_spherical_system.hpp"
#include "trajectory_functions/trajectory_functions.hpp"

Coord calculate_update_position_interface(const Complex& targCom, const Coord ifacecrds) // iface is cardesian coords
{
    Coord finalcrds; // for output
    Coord trajTrans = targCom.trajTrans;
    double dangle = targCom.trajRot.x;
    if (trajTrans.get_magnitude() < 1E-14) {
        finalcrds = ifacecrds;
        return finalcrds;
    }
    
    // calculates where the new center of mass would be if it were to move
    Coord COM = targCom.comCoord;
    Coord COMnew = targCom.comCoord + targCom.trajTrans;
    std::array<double, 9> Crdset = inner_coord_set(COM, COMnew);
    std::array<double, 9> Crdsetnew = inner_coord_set_new(COM, COMnew);

    std::cerr << "dangle: " << dangle << std::endl;
    std::cerr << "ifacecrds: " << ifacecrds.x << ", " << ifacecrds.y << ", " << ifacecrds.z << std::endl;
    std::cerr << "COM: " << COM.x << ", " << COM.y << ", " << COM.z << std::endl;
    std::cerr << "COMnew: " << COMnew.x << ", " << COMnew.y << ", " << COMnew.z << std::endl;
    std::cerr << "Crdset: ";
    for(int i=0; i<9; i++)
    {
        std::cerr << Crdset[i] << " ";
    }
    std::cerr << std::endl;
    std::cerr << "Crdsetnew: ";
    for(int i=0; i<9; i++)
    {
        std::cerr << Crdsetnew[i] << " ";
    }
    std::cerr << std::endl;

    // updates interface coordinates
    finalcrds = translate_on_sphere(ifacecrds, COM, COMnew, Crdset, Crdsetnew);
    finalcrds = rotate_on_sphere(finalcrds, COMnew, Crdsetnew, dangle);
    return finalcrds;
}