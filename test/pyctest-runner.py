#!/usr/bin/env python3

import os, sys, platform
import multiprocessing as mp
import pyctest.pyctest as pyctest
import pyctest.helpers as helpers

# paths are relative to this directory
os.chdir(os.path.dirname(os.path.abspath(__file__)))
directory = "./"

# these are required

pyctest.PROJECT_NAME = "AORSA"
pyctest.SOURCE_DIRECTORY = directory
pyctest.BINARY_DIRECTORY = directory

args = helpers.ArgumentParser(pyctest.PROJECT_NAME,
                              pyctest.SOURCE_DIRECTORY,
                              pyctest.BINARY_DIRECTORY).parse_args()

pyctest.BUILD_COMMAND = "make -C .."

test = pyctest.test()
test.SetName("Helicon")
test.SetProperty("WORKING_DIRECTORY","DIIID-helicon")
test.SetCommand(["./test.sh"])

test = pyctest.test()
test.SetName("Whistler")
test.SetProperty("WORKING_DIRECTORY","DIIID-whistler")
test.SetCommand(["./test.sh"])

test = pyctest.test()
test.SetName("JET")
test.SetProperty("WORKING_DIRECTORY","529-JET")
test.SetProperty("PROCESSORS","4")
test.SetCommand(["./test.sh"])

test = pyctest.test()
test.SetName("JET-ql")
test.SetProperty("WORKING_DIRECTORY","529-JET-ql")
test.SetProperty("PROCESSORS","4")
test.SetCommand(["./test.sh"])

test = pyctest.test()
test.SetName("JET-cql3d")
test.SetProperty("WORKING_DIRECTORY","529-JET-cql3d")
test.SetProperty("PROCESSORS","4")
test.SetCommand(["./test.sh"])

test = pyctest.test()
test.SetName("Mirror")
test.SetProperty("WORKING_DIRECTORY","WHAM-mirror")
test.SetProperty("PROCESSORS","4")
test.SetCommand(["./test.sh"])

pyctest.run()
