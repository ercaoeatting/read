
LIB_OBJ = -lifcore -limf
  CCC     =icc#/usr/compiler/intel_cc_80/bin/icc #g++
  FC      =ifort#/usr/compiler/intel_fc_80/bin/ifort#g77
#OPTS	= -O3
OPTS	= -g
CFLAGS	=${OPTS} #-O3
FFLAGS  =${OPTS} #-O3
EXE 	= geom-read-long-ipat3.x

COBJ	= num2char.o timer.o io.o adjustnorm.o cdbpth.o geominfo.o main.o \
	 equaledge.o convert.o	
FOBJ    = readcatia.o


ifeq ($(compiler), intel)
$(EXE) : $(FOBJ) $(COBJ)
	$(CCC) $(CFLAGS) $(FOBJ) $(COBJ) $(LIB_OBJ) -o $@ 
#$(LIB_OBJ)
#$(LIB_OBJ) $(LIB_DIR)

else

$(EXE)	: $(FOBJ) $(COBJ)
	$(CCC) $(CFLAGS) $(FOBJ) $(COBJ) $(LIB_OBJ) -o $@

endif



$(fOBJ):%.o:%.f
	$(FC) -c $(FFLAGS) $< -o $@
$(COBJ):%.o:%.c
	$(CCC) -c $(CFLAGS) $< -o $@

.PHONY: clean
clean: 
	rm $(COBJ) $(FOBJ) $(EXE)

