# Exploring Tightly Coupled GPS - INS fusion 
I'm using this readme as a log for making notes on my learnings as I explore this approach to GNSS degraded navigation. 

# 4/24/26
I tried implementing a tightly coupled GPS INS EKF. It uses range from one satellite that is orbitting at a standard altitude and speed for a GPS sat. The plane whos state we are estimating starts at 4000 m MSL and is going 300 m/s, just below the speed of sound. It starts at the top of a circular trajectory. The satellite starts at about 45 degrees CW to the plane on its own orbit. 

I simulate noisy and bias drifting accel and gyro. The entire system is in 2d estimating state on SE(2). 

The state estimate is plotted against truth. There is significant diversion from the truth but it's not a terrible estimate considering the measurement, a range from a single satellite, is only constraining the estimate along the LOS to the satellite.

Next time, I will add a second satellite about 45-90 degrees away from the first and see how that improves the estimate. # tc_gnss_fusion
