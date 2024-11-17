1)
Order -- 2
m  L2-error
5  1.21
50 9.9e-01
100 6.9e-01
200 3.22e-01

m -- 50
order  L2-error
2      9.9e-01
4      4.27e-01
6      1.78e-01
8      8.3e-02
10     4.22e-02
12     2.31e-02

Order 2 - m = 100, 200, 400
6.9e-01
3.22e-01  2
9.51e-02  3.4
Order 4
8.3e-02   
6.06e-03  13.7
3.83e-04  15.8
Order 6
8.81e-03
1.53e-04  52.9
2.45e-06  62.4
Order 12
3.77e-05
1.59e-07
9.61e-09

2)
1 and 2 okay
3 mad 4 a bit mad in middle but ends well behaved
3 ill posed for beta > 0

beta -1: 3 goes out of frame
beta -2: 3 goes to zero
E +/- sqrt(mu/eps)*H, E +/- beta*H

In 3, we see that the solution goes to infinity (magnetic field),
but for 4, we get a very oscillative solution

3)
Magnitude magnetic field < mag. el. field for e_r < 0 but still pos.
Reversed for e_r > 0
Increasing m does not seem to decrease the reflection error.
Same goes for order of accuracy

4)
non-reflecting BC - the solution goes out of frame
eps_2 > 1, the waves travel slower slower in medium 2, and the amplitude seems to be the same as before the wave hit medium 2
eps_2 < 0 but pos., the waves travel faster in medium 2, and the amplitude i vague