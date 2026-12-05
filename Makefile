#
# Authors:
# Riccardo Farinelli 	<rfarinelli@fe.infn.it>
# Lia Lavezzi        	<lia.lavezzi@to.infn.it>
# Francesco Chiapponi 	<chiappon@bo.infn.it>
#
# All rights reserved
# For the licensing terms see $PARSIFAL/LICENSE
#

PARSIFAL ?= $(CURDIR)

SRC  = $(PARSIFAL)/src
LIB  = $(PARSIFAL)/lib
BIN  = $(PARSIFAL)/bin
LOG  = $(PARSIFAL)/log
DATA = $(PARSIFAL)/data
PDF  = $(PARSIFAL)/pdf
INC  = $(addprefix -I,$(SRC))

vpath %.C $(SRC)

CC      = g++
OPTFLAGS = -O3
ifeq ($(NATIVE),1)
OPTFLAGS += -march=native
endif
# -MMD -MP automatically generates .d header dependency files next to each .o
CCFLAGS = -c $(OPTFLAGS) -g -Wall -Wno-deprecated -fopenmp -MMD -MP

LD      = g++
LDFLAGS = -Wall -fopenmp
LDLIBS  = -lGui -lTreePlayer
# YOU SHOULD ACTIVE -Wall  every time !!!!

ROOTINCS := $(shell root-config --cflags)
ROOTLIBS := $(shell root-config --glibs) -lMinuit -fopenmp
LIBS     = $(LIB)

EXEC2        = Simulate
COMPONENTS2  = main/main_sim main/Parsifal Geometry/Geometry Particle/Particle Ionization/Ionization ElectronDrift/ElectronDrift DetectorGain/DetectorGain Readout/Readout Resistive/Resistive Signal/Signal Reconstruction/Reconstruction
BIN_EXEC2    = $(BIN)/$(EXEC2)

EXEC3        = Analysis
COMPONENTS3  = main/main_ana
BIN_EXEC3    = $(BIN)/$(EXEC3)

LIB_SUBDIRS  = $(LIB) $(addprefix $(LIB)/,Geometry Particle Ionization ElectronDrift DetectorGain Readout Reconstruction Resistive Signal main)

default: all

# Compile sources (order-only prerequisite ensures directories exist under make -j)
$(LIB)/%.o: %.C | $(LIB_SUBDIRS)
	@echo .
	@echo ... compiling source: $< to $@
	$(CC) $(CCFLAGS) $< $(ROOTINCS) $(INC) -o $@

# Link Simulate
$(BIN_EXEC2): $(addprefix $(LIB)/, $(addsuffix .o, $(COMPONENTS2))) | $(BIN)
	$(LD) $(LDFLAGS) $^ $(addprefix -L,$(LIBS)) $(ROOTLIBS) $(LDLIBS) -o $@

# Link Analysis
$(BIN_EXEC3): $(addprefix $(LIB)/, $(addsuffix .o, $(COMPONENTS3))) | $(BIN)
	$(LD) $(LDFLAGS) $^ $(addprefix -L,$(LIBS)) $(ROOTLIBS) $(LDLIBS) -o $@

# Auto-include generated header dependency files
DEPS = $(addprefix $(LIB)/, $(addsuffix .d, $(COMPONENTS2) $(COMPONENTS3)))
-include $(DEPS)

.PHONY : clean all sim ana test installdirs
clean:
	@echo ... cleaning
	rm -rf $(LIB) $(BIN)

$(LIB_SUBDIRS):
	mkdir -p $@
$(BIN):
	mkdir -p $(BIN)
$(LOG):
	mkdir -p $(LOG)
$(DATA):
	mkdir -p $(DATA)
	mkdir -p $(PDF)
	mkdir -p $(PDF)/backup
installdirs: $(LIB_SUBDIRS) $(BIN) $(LOG) $(DATA)
test: all
	bash $(PARSIFAL)/tests/regression_test.sh
sim: installdirs $(BIN_EXEC2)
ana: installdirs $(BIN_EXEC3)
all: sim ana
