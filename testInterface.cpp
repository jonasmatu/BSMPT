#include <iostream>
#include "include/BSMPTinterface.h"

int main(int argc, char **argv) {
  // std::vector<double> res = getGWParams(0.9, 0.004, 1000.0);
  // std::vector<double> res = getGWParams(1.0, 2.0, 2.0, 10.0);
  double res = getNuclTemp(1.0, 2.0, 2.0, 10.0);
  // std::cout << "Size of res: " << res.size() << std::endl;
  // std::cout << "alpha = " << res[0] << std::endl;
  // std::cout << "betaH = " << res[1] << std::endl;
  // std::cout << "Tperc = " << res[2] << std::endl;
  std::cout << "Tnuc = " << res << std::endl;
}
