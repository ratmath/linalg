// The docs' worker: answers exact computations off the page's main thread.
import { serveLinalg } from "./linalg.js?v=af897c876d";

serveLinalg(self);
