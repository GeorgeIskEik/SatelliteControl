
# SatelliteControl

This repository contains the process of developing a nonlinear controller for a CubeSat type satellite, taking into account basic spacecraft dynamics and control methods.

The controller was derived from a Lyapunov stability study, which can be found in Hanspeter Schaub and John L. Junkins work: "Analitycal Mechanics of Space Systems".
The mathematical model contains attitude description and kinematics based on Modified Rodrigues Parameters.

MRP's are projections of quaternions in a 3D hyperplane, combining the versatility of quaternions with the fundamental 3-parameter set, characteristic of the majority of attitude description methods in three dimensional space.

The simulation works in two modes:
- one for detumbling, i.e., bringing the system angular velocities to zero from a chaotic spin.
- one for reference tracking, an arbitrary trajectory can be declared as reference and the spacecraft will follow it. For this example a sine wave was declared sufficient.

As a theoretical support, my master's degree thesis describing this study will also be attatched.

## Theoretical structure of the study
1. Closed loop dynamics are simulated in "MRP_TargetTracking.m" for a set of initial values that do not represent the real system.
2. "ReactionWheelFBControl.m" contains an updated version with inertial tensor extracted directly from the CAD model.
3. The final version "ReactionWheelSSErrorCorrection.m" adds a method of error tracking and integration, reducing steady state error and an optimal bang-bang-like controller that keeps the actuators out of saturation while giving the most torque output capable.
4. The animations take the system's dynamics integrated in the previous step and apply specific rotations on the solid object provided in STEP format.

The final project resides in "Complete satellite dynamics simulation", anything besides is a two years prior early implementation that did not turn out successful. 

## Future developments 

As the controller proved to stabilize the spacecraft in this contstructed environment, a physical implementation based on Kalman filter sensor fusion is to follow.

