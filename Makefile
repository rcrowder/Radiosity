CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -Wpedantic -Isrc
LDFLAGS  = -lGL -lGLU -lglut -lm -pthread

# Data files and headers the test binaries depend on
HEADERS = $(wildcard src/*.h src/*.inc)

SRC = src/main.cpp \
      src/scene.cpp \
      src/hemicube.cpp \
      src/radiosity.cpp \
      src/render.cpp \
      src/discmesh.cpp \
      src/teapot.cpp \
      src/platonic.cpp \
      src/columns.cpp \
      src/memory_check.cpp \
      src/ppm.cpp \
      src/raytrace.cpp \
      src/plate_scene.cpp \
      src/noise.cpp \
      src/marble.cpp

OBJDIR = obj
OBJ    = $(patsubst src/%.cpp,$(OBJDIR)/%.o,$(SRC))
TARGET = radiosity

TEST_TARGET = tests/test_discmesh
TEST_SRC    = tests/test_discmesh.cpp src/scene.cpp src/discmesh.cpp

COLUMNS_TEST_TARGET = tests/test_columns
COLUMNS_TEST_SRC    = tests/test_columns.cpp src/scene.cpp src/columns.cpp \
                      src/platonic.cpp src/teapot.cpp

SOLVER_TEST_TARGET = tests/test_radiosity
SOLVER_TEST_SRC    = tests/test_radiosity.cpp src/scene.cpp src/radiosity.cpp

MEMORY_TEST_TARGET = tests/test_memory_check
MEMORY_TEST_SRC    = tests/test_memory_check.cpp src/memory_check.cpp

RAYTRACE_TEST_TARGET = tests/test_raytrace
RAYTRACE_TEST_SRC    = tests/test_raytrace.cpp src/raytrace.cpp src/plate_scene.cpp \
                       src/scene.cpp src/platonic.cpp src/teapot.cpp \
                       src/noise.cpp src/marble.cpp

.PHONY: all clean test

all: $(TARGET)

test: $(TEST_TARGET) $(COLUMNS_TEST_TARGET) $(SOLVER_TEST_TARGET) $(MEMORY_TEST_TARGET) $(RAYTRACE_TEST_TARGET)
	./$(TEST_TARGET)
	./$(COLUMNS_TEST_TARGET)
	./$(SOLVER_TEST_TARGET)
	./$(MEMORY_TEST_TARGET)
	./$(RAYTRACE_TEST_TARGET)

$(TEST_TARGET): $(TEST_SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp,$^)

$(COLUMNS_TEST_TARGET): $(COLUMNS_TEST_SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp,$^)

$(SOLVER_TEST_TARGET): $(SOLVER_TEST_SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp,$^)

$(MEMORY_TEST_TARGET): $(MEMORY_TEST_SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp,$^)

$(RAYTRACE_TEST_TARGET): $(RAYTRACE_TEST_SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp,$^) -pthread

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

# -MMD -MP writes a .d file listing the headers each object includes, so that
# editing a header rebuilds everything that uses it.
$(OBJDIR)/%.o: src/%.cpp Makefile | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -MMD -MP -c -o $@ $<

-include $(OBJ:.o=.d)

$(OBJDIR):
	mkdir -p $(OBJDIR)

clean:
	rm -rf $(OBJDIR) $(TARGET) $(TEST_TARGET) $(COLUMNS_TEST_TARGET) $(SOLVER_TEST_TARGET) $(MEMORY_TEST_TARGET) $(RAYTRACE_TEST_TARGET)
