build: ripser


all: ripser ripser-coeff ripser-debug ripser-inorder ripser-inorder-debug


ripser: ripser.cpp
	c++ -std=c++11 -Wall ripser.cpp -o ripser -O3 -D NDEBUG

ripser-coeff: ripser.cpp
	c++ -std=c++11 -Wall ripser.cpp -o ripser-coeff -O3 -D NDEBUG -D USE_COEFFICIENTS

ripser-debug: ripser.cpp
	c++ -std=c++11 -Wall ripser.cpp -o ripser-debug -g

ripser-inorder: ripser.cpp
	c++ -std=c++11 -Wall ripser.cpp -o ripser-inorder -O3 -D NDEBUG -D INORDER

ripser-inorder-debug: ripser.cpp
	c++ -std=c++11 -Wall ripser.cpp -o ripser-inorder-debug -g -D INORDER

clean:
	rm -f ripser ripser-coeff ripser-debug ripser-inorder ripser-inorder-debug
