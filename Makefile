# Compiler, MODIFIED
CXX = g++
CXXFLAGS = -std=c++17 -O2 -fPIC -Iinclude -I/usr/local/include -I/usr/include/eigen3

# Source and object files
SRC = src/drag.C
OBJ = $(SRC:.C=.o)

# Output shared library
LIB = libdrag.so

# Default target
all: $(LIB)

# Compile source to object
%.o: %.C
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Link shared library, MODIFIED
$(LIB): $(OBJ)
	$(CXX) -shared -o $@ $^ -lGeographicLib -L/usr/local/lib -lnrlmsise00

# Clean build files
clean:
	rm -f $(OBJ) $(LIB)

# Install target (flat layout)
install: $(LIB)
# Create include and lib directories
	mkdir -p /opt/drag/include
	mkdir -p /opt/drag/lib

# Copy the shared library
	cp $(LIB) /opt/drag/lib/

# Copy public header(s) to flat include
	cp include/drag.H /opt/drag/include/
	cp include/SunMoonEphemeris.H /opt/drag/include/
