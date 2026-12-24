# Path to capd-config of a CAPD 6.1 build (see INSTALL.md)
CAPD ?= $(HOME)/opt/capd/install/bin/capd-config
capd_check: capd_check.cpp
	g++ capd_check.cpp -o $@ `$(CAPD) --cflags --libs`
