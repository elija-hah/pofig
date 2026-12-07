#include "scheme/scheme_factory.h"
#include "scheme/godunov_scheme.h"
#include "scheme/godunov_kolgan_scheme.h"
#include "scheme/godunov_kolgan_rodionov_scheme.h"
#include <stdexcept>

std::unique_ptr<IScheme> createScheme(const std::string& name) {
    if (name == "godunov") {
        return std::make_unique<GodunovScheme>();
    } else if (name == "godunov_kolgan") {
        return std::make_unique<GodunovKolganScheme>();
    } else if (name == "godunov_kolgan_rodionov") {
        return std::make_unique<GodunovKolganRodionovScheme>();
    }
    
    throw std::runtime_error("Неизвестная схема: " + name);
}