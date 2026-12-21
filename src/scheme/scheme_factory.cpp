#include "scheme/scheme_factory.h"
#include "scheme/godunov_scheme.h"
#include "scheme/godunov_kolgan_scheme.h"
#include "scheme/godunov_kolgan_rodionov_scheme.h"
#include "scheme/eno3_scheme.h"
#include "scheme/weno5_scheme.h"
#include "scheme/semenov_scheme.h"
#include "scheme/cross_scheme.h"
#include "scheme/maccormack_scheme.h"
#include <stdexcept>

std::unique_ptr<IScheme> createScheme(const std::string& name) {
    if (name == "godunov") {
        return std::make_unique<GodunovScheme>();
    } else if (name == "godunov_kolgan") {
        return std::make_unique<GodunovKolganScheme>();
    } else if (name == "godunov_kolgan_rodionov") {
        return std::make_unique<GodunovKolganRodionovScheme>();
    } else if (name == "eno3") {
        return std::make_unique<ENO3Scheme>();
    } else if (name == "weno5") {
        return std::make_unique<WENO5Scheme>();
    } else if (name == "semenov") {
        return std::make_unique<SemenovScheme>();
    } else if (name == "cross") {
        return std::make_unique<CrossScheme>();
    } else if (name == "maccormack") {
        return std::make_unique<MaccormackScheme>();
    }
    
    throw std::runtime_error("Неизвестная схема: " + name);
}