Starpolytrope

Short explanation of starpolytrope.c

It accepts gamma, which is from pV^(gamma) = const. and pointer to K, which comes from rho = K*p^(1/gamma). It also accepts pointer pointing to array of size 3 that points to empty arrays (at the start).
This is later used to extract the data back in the python script, this way it makes python garbage collector handle the heap, while I dont have to deal with memory leaks in C.
starpolytrope.c uses a bit different converging algorithm for K. Everytime that the mass for given K after adding delta_K flips from too low to higher mass than the initial mass and vice versa, the value a_step,
which determines the size of the delta_K step, gets multiplied by factor 0.6 (damping term), which prevents any divergence and makes it converge. Also number of steps taken since the last flip from too high to too low mass and vice versa gets used to calculate step delta_K and delta_k gets multiplied by l^1.2, where l is the number of steps since last flip, sort of dynamic step size acceletator. This makes it converge a lot faster.
Also another thing I forgot about, to speed the code up, it checks whether the difference in the star mass and the mass in the layers above divided by the volume left, equivalently the average density in the volume left,
is smaller than the density in the last iterated shell, if that is true then we can be sure that the resulting star for given K is too massive.

Also, you should use parameter values in SI units, when plugging in the parameters into the getsph function. Another note: It converts all the SI units to units in solar radius, mass of Sun and uses G=1, which results in internal time unit of about 1593 seconds, because it is more convenient and makes overflow of the double datatype less likely. The resuting output is again in SI units.

How to (re)compile:

In some cases when you change internal parameters inside starpolytrope.c like mass, surface temperature, etc. you might want to recompile it and change the path to the compiled c code in the python file for plotting.
You can recompile using the following command:

gcc -shared -fPIC -O3 path_to_file.c -o path_to_file.so -lm

Dont forget to later change the path to the compiled c code in the python file for plotting.