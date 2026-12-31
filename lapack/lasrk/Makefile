TOPDIR	= ../..
include ../../Makefile.system

SBLASOBJS = slasrk.$(SUFFIX)
DBLASOBJS = dlasrk.$(SUFFIX)

ifeq "$(or $(BUILD_SINGLE),$(BUILD_COMPLEX))" ""
SBLASOBJS=
endif
ifeq "$(or $(BUILD_DOUBLE),$(BUILD_COMPLEX16))" ""
DBLASOBJS=
endif

slasrk.$(SUFFIX) : lasrk.c
	$(CC) -c $(CFLAGS) -UCOMPLEX -UDOUBLE $< -o $(@F)
dlasrk.$(SUFFIX) : lasrk.c
	$(CC) -c $(CFLAGS) -UCOMPLEX -DDOUBLE $< -o $(@F)
slasrk.$(PSUFFIX) : lasrk.c
	$(CC) -c $(PFLAGS) -UCOMPLEX -UDOUBLE $< -o $(@F)
dlasrk.$(PSUFFIX) : lasrk.c
	$(CC) -c $(PFLAGS) -UCOMPLEX -DDOUBLE $< -o $(@F)

include ../../Makefile.tail
