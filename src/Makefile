BUILD ?= release

BUILD_DIR_BASE := build
BUILD_DIR ?= $(BUILD_DIR_BASE)/default

SRC_PTOF := $(or $(wildcard $(BUILD_DIR)/ParticleTrackingOF.cpp),\
ParticleTrackingOF.cpp)
SRC_PTOF_TP := $(or $(wildcard \
$(BUILD_DIR)/ParticleTrackingOF_TwoPhaseNonStationary.cpp),\
ParticleTrackingOF_TwoPhaseNonStationary.cpp)

ifneq ($(findstring darwin,$(WM_ARCH)),)
	CXX := clang++
else ifneq ($(findstring linux,$(WM_ARCH)),)
	CXX := g++
endif

PTHOFINC ?= $(FOAM_SRC)
PTHOFLIB ?= $(FOAM_LIBBIN)
PTH ?= ../include
PTHBIN_BASE ?= ../bin
PTHBIN.release = $(PTHBIN_BASE)/release
PTHBIN.debug = $(PTHBIN_BASE)/debug
PTHBIN ?= $(PTHBIN.$(BUILD))

OPT.release := -DNDEBUG -O3
OPT.debug := -DFULLDEBUG -g -O0
OPT := $(OPT.$(BUILD))
WFLAGS := -Wall -Wextra -Wno-unused-parameter
LIB := -L$(PTHOFLIB) -L$(PTHOFLIB)/sys-openmpi

ifeq ($(CXX),g++)
	PFLAGS += -fopenmp
	PLFLAGS += -fopenmp
endif

ifeq ($(CXX),clang++)
	WFLAGS += -Wno-undefined-var-template
	ifneq ($(findstring darwin,$(WM_ARCH)),)
		PFLAGS += -Xclang -fopenmp -fopenmp-version=45
		PLFLAGS += -lomp
		PLIB += -L/usr/local/opt/libomp/lib
		PINC += -I/usr/local/opt/libomp/include
	else ifneq ($(findstring linux,$(WM_ARCH)),)
		PFLAGS += -fopenmp=libomp
		PLFLAGS += -fopenmp=libomp -pthread
	endif
endif

INC := -I. \
-I/usr/local/include \
-I$(PTH) \
-isystem$(PTHOFINC)/finiteVolume/lnInclude \
-isystem$(PTHOFINC)/meshTools/lnInclude \
-isystem$(PTHOFINC)/OpenFOAM/lnInclude \
-isystem$(PTHOFINC)/OSspecific/POSIX/lnInclude

CXXFLAGS := -std=c++17 \
-MMD -MP \
-DOPENFOAM=$(WM_PROJECT_VERSION) \
-DWM_$(WM_PRECISION_OPTION) \
-DWM_LABEL_SIZE=$(WM_LABEL_SIZE) \
-DNoRepository \
$(OPT) \
$(WFLAGS)

LFLAGS := -ltbb \
-lPstream \
-lfiniteVolume \
-lmeshTools \
-lOpenFOAM \
-Wl,-undefined,dynamic_lookup
LFLAGST = $(LFLAGS) -ltwoPhaseProperties

DFLAGS.release :=
DFLAGS.debug := -ggdb3 -D_GLIBCXX_ASSERTIONS -fsanitize=address
DFLAGS := $(DFLAGS.$(BUILD))

.PHONY: all serial parallel clean

.DEFAULT_GOAL := all

DEPS := $(wildcard $(BUILD_DIR)/*.d)
-include $(DEPS)


# Bundled targets

all: ParticleTrackingOF_serial \
ParticleTrackingOF_TwoPhaseNonStationary_serial \
ParticleTrackingOF_parallel \
ParticleTrackingOF_TwoPhaseNonStationary_parallel

serial: ParticleTrackingOF_serial \
ParticleTrackingOF_TwoPhaseNonStationary_serial

parallel: ParticleTrackingOF_parallel \
ParticleTrackingOF_TwoPhaseNonStationary_parallel


# Serial compile rules

$(BUILD_DIR)/ParticleTrackingOF_serial.o: $(SRC_PTOF)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DFLAGS) $(INC) -o $@ -c $<

$(BUILD_DIR)/ParticleTrackingOF_TwoPhaseNonStationary_serial.o: $(SRC_PTOF_TP)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DFLAGS) $(INC) -o $@ -c $<


# Parallel compile rules

$(BUILD_DIR)/ParticleTrackingOF_parallel.o: $(SRC_PTOF)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DFLAGS) $(PFLAGS) $(INC) $(PINC) -o $@ -c $<

$(BUILD_DIR)/ParticleTrackingOF_TwoPhaseNonStationary_parallel.o: \
$(SRC_PTOF_TP)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DFLAGS) $(PFLAGS) $(INC) $(PINC) -o $@ -c $<


# Link rules

ParticleTrackingOF_serial: $(BUILD_DIR)/ParticleTrackingOF_serial.o
	@mkdir -p $(PTHBIN)
	$(CXX) $(LIB) $(WFLAGS) $(DFLAGS) $(OPT) -o $(PTHBIN)/$@ $< $(LFLAGS)

ParticleTrackingOF_TwoPhaseNonStationary_serial: \
$(BUILD_DIR)/ParticleTrackingOF_TwoPhaseNonStationary_serial.o
	@mkdir -p $(PTHBIN)
	$(CXX) $(LIB) $(WFLAGS) $(DFLAGS) $(OPT) \
		-o $(PTHBIN)/$@ $< $(LFLAGST)

ParticleTrackingOF_parallel: $(BUILD_DIR)/ParticleTrackingOF_parallel.o
	@mkdir -p $(PTHBIN)
	$(CXX) $(LIB) $(PLIB) $(WFLAGS) $(DFLAGS) $(OPT) \
		-o $(PTHBIN)/$@ $< $(LFLAGS) $(PLFLAGS)

ParticleTrackingOF_TwoPhaseNonStationary_parallel: \
$(BUILD_DIR)/ParticleTrackingOF_TwoPhaseNonStationary_parallel.o
	@mkdir -p $(PTHBIN)
	$(CXX) $(LIB) $(PLIB) $(WFLAGS) $(DFLAGS) $(OPT) \
		-o $(PTHBIN)/$@ $< $(LFLAGST) $(PLFLAGS)


# Cleanup

clean:
	rm -rf $(BUILD_DIR_BASE)
	rm -rf $(PTHBIN_BASE)
