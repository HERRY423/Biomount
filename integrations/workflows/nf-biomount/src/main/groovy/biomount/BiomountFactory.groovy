package biomount

import nextflow.Session
import nextflow.trace.TraceObserver
import nextflow.trace.TraceObserverFactory

class BiomountFactory implements TraceObserverFactory {
    Collection<TraceObserver> create(Session session) { [new BiomountObserver()] }
}
