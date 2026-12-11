package at.mabs.stats;

import at.mabs.segment.*;
import java.lang.reflect.Field;
import java.util.*;

/** Read-only observer of the exact origins used by native Smark output.
 * No calls to RNG, no changes to trajectories, genealogy, or bit sets. */
public class HaploSweepFounderAudit implements StringStatsCollector {
    public HaploSweepFounderAudit() {}
    public void collectStats(SegmentEventRecoder recorder, StringBuilder builder) {
        int matches=0;
        try {
            Field field=MultiOriginMutation.class.getDeclaredField("origins");
            field.setAccessible(true);
            for (InfinteMutation mutation: recorder.getMutationsSorted()) {
                if (!(mutation instanceof MultiOriginMutation) || mutation.position!=0.5) continue;
                matches++;
                @SuppressWarnings("unchecked")
                List<FixedBitSet> origins=(List<FixedBitSet>)field.get(mutation);
                Set<Integer> represented=new HashSet<Integer>();
                StringJoiner labels=new StringJoiner(",");
                for(int i=0; i<mutation.leafSet.getTotalLeafCount(); i++) {
                    int label=0;
                    if(mutation.leafSet.contains(i)) {
                        for(int j=0;j<origins.size();j++) {
                            if(origins.get(j).contains(i)) {label=j+1;break;}
                        }
                        if(label==0) throw new IllegalStateException("Selected carrier without founder");
                        represented.add(label);
                    }
                    char nativeChar=mutation.tranlasteAtSample(i);
                    char expected=label==0?'0':label<Character.MAX_RADIX?Character.forDigit(label,Character.MAX_RADIX):'*';
                    if(nativeChar!=expected) throw new IllegalStateException("Native Smark/founder parity failure");
                    labels.add(Integer.toString(label));
                }
                builder.append("FOCAL_FOUNDER_COUNT:").append(represented.size()).append('\n');
                builder.append("FOCAL_FOUNDER_IDS:").append(labels.toString()).append('\n');
            }
            if(matches!=1) throw new IllegalStateException("Expected one selected marker, got "+matches);
        } catch (ReflectiveOperationException e) {throw new RuntimeException(e);}
    }
    public void summary(StringBuilder builder) {}
}
