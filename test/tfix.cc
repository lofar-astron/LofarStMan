//# tfix.cc: Fix oldMSs by adding WEIGHT_SPECTRUM column
//# Copyright (C) 2009
//# ASTRON (Netherlands Institute for Radio Astronomy)
//# P.O.Box 2, 7990 AA Dwingeloo, The Netherlands
//#
//# This file is part of the LOFAR software suite.
//# The LOFAR software suite is free software: you can redistribute it and/or
//# modify it under the terms of the GNU General Public License as published
//# by the Free Software Foundation, either version 3 of the License, or
//# (at your option) any later version.
//#
//# The LOFAR software suite is distributed in the hope that it will be useful,
//# but WITHOUT ANY WARRANTY; without even the implied warranty of
//# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//# GNU General Public License for more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with the LOFAR software suite. If not, see <http://www.gnu.org/licenses/>.
//#
//# $Id$

#include "LofarStMan/LofarStMan.h"

#include <iostream>

#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/ArrColDesc.h>
#include <casacore/casa/Exceptions/Error.h>

using casacore::ArrayColumnDesc;
using casacore::Table;
using casacore::TableDesc;

using LOFAR::LofarStMan;

// This program adds column WEIGHT_SPECTRUM using LofarStMan.
// It adds it to the existing LofarStMan data manager in an MS, otherwise
// another data manager is created whih will not be able to find the data files.

void fixTable (const std::string& name)
{
  Table t(name, Table::Update);
  if (t.tableDesc().isColumn("WEIGHT_SPECTRUM")) {
    std::cout << "MS already contains column WEIGHT_SPECTRUM\n";
  } else {
    TableDesc td;
    ArrayColumnDesc<float> cd("WEIGHT_SPECTRUM");
    //# Note: true means add to existing LofarStMan.
    t.addColumn (cd, "LofarStMan", true);
    std::cout << "Added column WEIGHT_SPECTRUM to the MS\n";
  }
}

int main (int argc, char* argv[])
{
  try {
    // Register LofarStMan to be able to read it back.
    LofarStMan::registerClass();
    if (argc <= 1) {
      std::cout << "Run as:  tfix msname\n";
      return 0;
    }
    fixTable (argv[1]);
  } catch (casacore::AipsError& x) {
    std::cout << "Caught an exception: " << x.getMesg() << '\n';
    return 1;
  } 
  return 0;                           // exit with success status
}
