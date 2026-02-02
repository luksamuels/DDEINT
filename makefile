# default
test: build/ode.o build/dopri_5.o build/vectorops.o build/test.o build/dopri_5_step.o 
	g++ -o build/test build/ode.o build/dopri_5.o build/vectorops.o build/test.o build/dopri_5_step.o

build/ode.o: base/ode.cpp base/ode.hpp
	g++ -o build/ode.o -c base/ode.cpp

build/dopri_5.o: dopri/dopri_5.cpp base/ode.hpp
	g++ -o build/dopri_5.o -c dopri/dopri_5.cpp

build/dopri_5_step.o: dopri/dopri_5_step.cpp base/ode.hpp
	g++ -o build/dopri_5_step.o -c dopri/dopri_5_step.cpp

build/rk4.o: runge-kutta/rk4.cpp base/ode.hpp
	g++ -o build/rk4.o -c runge-kutta/rk4.cpp

build/vectorops.o: utils/vectorops.cpp utils/vectorops.hpp
	g++ -o build/vectorops.o -c utils/vectorops.cpp

build/test.o: test/testdriver.cpp utils/vectorops.hpp base/ode.hpp
	g++ -o build/test.o -c test/testdriver.cpp

clean:
	rm build/*

