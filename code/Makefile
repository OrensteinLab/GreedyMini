CXX ?= g++
CXXFLAGS ?= -std=c++20 -O3 -pthread -Wall -Wextra
INCLUDES ?= -I.

SRCS = Minimizers.cpp canonical.cpp density_and_gc.cpp functions.cpp particular.cpp runs.cpp swapper.cpp tools.cpp
OBJS = $(SRCS:.cpp=.o)
TARGET = GreedyMini

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS) -lpthread

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all clean
