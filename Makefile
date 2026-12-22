CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -Wpedantic -Isrc
LDFLAGS  = -lGL -lGLU -lglut -lm

SRC = src/main.cpp \
      src/scene.cpp \
      src/hemicube.cpp \
      src/radiosity.cpp \
      src/render.cpp \
      src/discmesh.cpp \
      src/teapot.cpp \
      src/platonic.cpp \
      src/columns.cpp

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

.PHONY: all clean test

all: $(TARGET)

test: $(TEST_TARGET) $(COLUMNS_TEST_TARGET) $(SOLVER_TEST_TARGET)
	./$(TEST_TARGET)
	./$(COLUMNS_TEST_TARGET)
	./$(SOLVER_TEST_TARGET)

$(TEST_TARGET): $(TEST_SRC)
	$(CXX) $(CXXFLAGS) -o $@ $^

$(COLUMNS_TEST_TARGET): $(COLUMNS_TEST_SRC)
	$(CXX) $(CXXFLAGS) -o $@ $^

$(SOLVER_TEST_TARGET): $(SOLVER_TEST_SRC)
	$(CXX) $(CXXFLAGS) -o $@ $^

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(OBJDIR)/%.o: src/%.cpp | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -c -o $@ $<

$(OBJDIR):
	mkdir -p $(OBJDIR)

clean:
	rm -rf $(OBJDIR) $(TARGET)
