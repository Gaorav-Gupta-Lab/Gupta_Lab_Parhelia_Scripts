## VERAO GLOBAL
## (С) Parhelia Biosciences Corporation 2025-2026
## Last updated by Nels Wedin Mar 9 2025. nwedin_20250303
## closeShutter using home to accomodate Api 2.18
## washSamples using check to accomodate Api 2.18
## apply_and_incubate using int check to accomodate Api 2.18
## apply_and_incubate using transfer to decrease drops going around
### GLOBAL FUNCTIONS - AUTO-GENERATED - DO NOT MODIFY ###

from opentrons import protocol_api
import json
from collections import defaultdict
import serial
import time
from itertools import chain

####################GENERAL SETUP###############################
volume_counter = defaultdict(int)
debug = False

####################FIXED RUN PARAMETERS#########################
default_flow_rate = 50
well_flow_rate = 1
sample_flow_rate = 0.2
aspiration_gap = 0
dispensing_gap = 0
extra_bottom_gap = 0

testmode = False

class Object:
    # constructor
    def __init__(self, dict1=None):
        if dict1 != None:
            self.__dict__.update(dict1)
        else:
            pass

class Table:
    def __init__(self, rows, columns, values):
        self.rows = rows
        self.columns = columns
        self.values = values
        self.populate_wells_dict()

    def __init__(self, text):
        lines = text.splitlines()
        #deleting the first line if it's empty
        if not lines[0]:
            lines.pop(0)
        #print ('lines:')
        #print(lines)
        columns = lines[0].split()
        #print ('columns:')
        #print(columns)
        lines.pop(0)
        #print ('lines after pop(0):')
        #print(lines)
        lines = [x.split() for x in lines]
        #print ('lines after splitting:')
        #print(lines)
        rows = [x.pop(0) for x in lines]
        #print ('rows:')
        #print(rows)

        values  = [[(None if y == "." else y.split("|")) for y in x] for x in lines]
        #print ('values:')
        #print(values)
        self.rows       = rows
        self.columns    = columns
        self.values     = values
        self.populate_wells_dict()

    def populate_wells_dict(self):
        self.xy_index = defaultdict()
        for i in range (len(self.rows)):
            for j in range (len(self.columns)):
                key_val = self.values[i][j]
                if key_val is None: continue
                key = key_val[0]
                if key in self.xy_index: raise Exception("Duplicate key: " + key)
                self.xy_index[key]=(i, j)

class ColdPlateSlimDriver:
    def __init__(
            self,
            protocol_context,
            temp_mode_number=0,
            max_temp_lag=0,
            heating_rate_deg_per_min=100,
            cooling_rate_deg_per_min=100,
    ):
        self.serial_number = "29517"
        self.device_name = "/dev/ttyUSB" + str(temp_mode_number)
        self.baudrate = 9600
        self.bytesize = serial.EIGHTBITS
        self.parity = serial.PARITY_NONE
        self.stopbits = serial.STOPBITS_ONE
        self.read_timeout = 2
        self.write_timeout = 2
        self.height = 45

        self.temp = 20
        self.max_temp_lag = max_temp_lag
        self.heating_rate_deg_per_amin = heating_rate_deg_per_min
        self.cooling_rate_deg_per_min = cooling_rate_deg_per_min
        self.protocol = protocol_context

        # check context, skip if simulating Linux
        if protocol_context.is_simulating():
            print("simulation detected")
            print("Initializing in the dummy mode")
            self.serial_object = None
            self.max_temp_lag = 0
            self.heating_rate_deg_per_min = 1000
            self.cooling_rate_deg_per_min = 1000
        else:
            print("execution mode")
            print("Initializing in the real deal mode")
            self.serial_object = serial.Serial(
                port=self.device_name,
                baudrate=self.baudrate,
                bytesize=self.bytesize,
                parity=self.parity,
                stopbits=self.stopbits,
                timeout=self.read_timeout,
                write_timeout=self.write_timeout,
            )

    @property
    def temperature(self):
        return self.get_temp()

    def _reset_buffers(self):
        """
        Worker function
        """
        if self.serial_object is None:
            return
        self.serial_object.reset_input_buffer()
        self.serial_object.reset_output_buffer()

    def _read_response(self):
        """
        Worker function
        """
        if self.serial_object is None:
            return "dummy response"

        output_lines = self.serial_object.readlines()
        output_string = "".join(l.decode("utf-8") for l in output_lines)
        return output_string

    def _send_command(self, my_command):
        """
        Worker function
        """
        SERIAL_ACK = "\r\n"

        command = my_command
        command += SERIAL_ACK

        if self.serial_object is None:
            print("sending dummy command: " + my_command)
            return

        self.serial_object.write(command.encode())
        self.serial_object.flush()
        return self._read_response()

    def get_info(self):
        if self.serial_object is None:
            return "dummy info"
        return self._send_command("info")

    def get_temp(self):
        if self.serial_object is None:
            return self.temp
        t = self._send_command("getTempActual")
        return float(t)

    def set_temp(self, my_temp):
        if self.serial_object is None:
            self.temp = my_temp
            return
        temp = float(my_temp) * 10
        temp = int(temp)
        self._send_command(f"setTempTarget{temp:03}")
        self._send_command("tempOn")

    def set_temperature(self, target_temp):
        self.set_temp_andWait(target_temp)

    def time_to_reach_sample_temp(self, delta_temp):
        x = delta_temp
        if(x>0):
            time = 0.364 + 0.559*x -0.0315*x**2 + 1.29E-03*x**3 -2.46E-05*x**4 + 2.21E-07*x**5 -7.09E-10*x**6
        else:
            time = -0.1 -0.329*x -0.00413*x**2 -0.0000569*x**3 + 0.0000000223*x**4
        return time

    def quick_temp(self, temp_target, overshot = 10, undershot=3):
        start_temp = self.get_temp()
        delta_temp = temp_target - start_temp

        if delta_temp > 0:
            overshot_temp = min(temp_target + overshot, 99.9)
            undershot_temp = delta_temp - undershot
        else:
            overshot_temp = max(temp_target - overshot, -10)
            undershot_temp = delta_temp + undershot

        delay_min = self.time_to_reach_sample_temp(undershot_temp)

        self.set_temp(overshot_temp)
        if testmode:
            delay_min = 0.1
        self.protocol.delay(minutes=delay_min, msg="quick_temp from " + str(start_temp) + " to " + str(temp_target))
        self.set_temp(temp_target)

    def set_temp_andWait(self, target_temp, timeout_min=30, tolerance=0.5):
        interval_sec = 10
        SEC_IN_MIN = 60

        curr_temp = self.get_temp()
        self.protocol.comment(
            f"Setting temperature. Current temp: {curr_temp}\nTarget temp: {target_temp}"
        )

        self.set_temp(target_temp)

        time_elapsed = 0

        while abs(self.get_temp() - target_temp) > tolerance:
            self.protocol.comment(
                f"Waiting for temp to reach target: {target_temp}, actual temp: {self.get_temp()}"
            )
            if not self.protocol.is_simulating():  # Skip delay during simulation
                time.sleep(interval_sec)
            time_elapsed += interval_sec
            if time_elapsed > timeout_min * SEC_IN_MIN:
                raise Exception("Temperature timeout")

        return target_temp

    def temp_off(self):
        if self.serial_object is None:
            self.temp = 25
        else:
            self._send_command("tempOff")

    def deactivate(self):
        self.temp_off()

    def __del__(self):
        self.temp_off()
        self.serial_object.close()

class ParLiquid:
    def __init__(self, name, color, well_list, volume):
        self.name = name
        self.color = color
        if not isinstance(well_list, list):
            well_list = [well_list]
        self.wells = well_list
        self.current_well = 0  # start with the first well
        self.volume = volume
        self.volume_used = 0  # start with no volume used

    def next_well(self):
        if self.current_well < len(self.wells) - 1:
            self.current_well += 1
        else:
            raise Exception(f"Out of wells for {self.name}")

    def dispense(self, volume):
        if self.volume < volume:
            self.next_well()
            self.volume = self.wells[self.current_well].volume
        self.volume -= volume
        self.volume_used += volume  # Assuming you want to track the total volume used

    def __str__(self):
        return f"Liquid: {self.name}\tVolume: {self.volume}\tVolume Used: {self.volume_used}\tNumber of Wells: {len(self.wells)}"

def washSamples(
        pipette,
        sourceLiquid,
        samples,
        volume,
        num_repeats=1,
        height_offset=0,
        aspiration_offset=0,
        dispensing_offset=0,
        keep_tip=False,
):
    try:
        iter(samples)
    except TypeError:
        samples = [samples]

    print("Samples are:")
    print(samples)

    if not pipette.has_tip:
        pipette.pick_up_tip()

    aspiration_offset += aspiration_gap
    dispensing_offset += dispensing_gap

    if isinstance(sourceLiquid, ParLiquid):
        sourceWell = sourceLiquid.wells[sourceLiquid.current_well]
    else:
        sourceWell = sourceLiquid

    for i in range(0, num_repeats):
        for sample in samples:  # iterate over samples
            if isinstance(sourceLiquid, ParLiquid):
                if sourceLiquid.volume - sourceLiquid.volume_used < volume:
                    sourceLiquid.next_well()  # update to the next well
                    sourceWell = sourceLiquid.wells[
                        sourceLiquid.current_well
                    ]  # update the current well
                    if sourceLiquid.volume - sourceLiquid.volume_used < volume:
                        raise Exception(f"Liquid depleted: {sourceLiquid}")
                sourceLiquid.volume_used += volume
            pipette.aspirate(
                volume,
                sourceWell.bottom(height_offset + aspiration_offset),
                rate=well_flow_rate,
            )
            # Small movement to allow liquid to enter tip if aspiration is too low.
            for k in range(2):
                pipette.move_to(sourceWell.bottom(k+1))
                time.sleep(0.33)
            # Safe height calculation for dispensing
            dispensing_height = max(0, height_offset + dispensing_offset)
            pipette.dispense(
                volume,
                sample.bottom(dispensing_height),
                rate=sample_flow_rate,
            )

            volume_counter[sourceLiquid] += volume

    if not keep_tip:
        pipette.drop_tip()


def puncture_wells(pipette, wells, height_offset=0, top_height_offset=-5, keep_tip=False):
    try:
        iter(wells)
    except TypeError:
        wells = [wells]
    if not pipette.has_tip:
        pipette.pick_up_tip()
    for well in wells:
        pipette.move_to(well.top(top_height_offset))
    if not keep_tip: pipette.drop_tip()

def dilute_and_apply_fixative(
        pipette,
        sourceSolutionWell,
        dilutant_buffer_well,
        samples,
        volume,
        height_offset=0,
        keep_tip=False,
):
    if not pipette.has_tip:
        pipette.pick_up_tip()
    # Diluting fixative:
    pipette.aspirate(volume, dilutant_buffer_well, rate=well_flow_rate)
    pipette.dispense(volume, sourceSolutionWell, rate=well_flow_rate)
    for iterator in range(0, 3):
        pipette.aspirate(volume, sourceSolutionWell, rate=well_flow_rate)
        pipette.dispense(volume, sourceSolutionWell, rate=well_flow_rate)

    washSamples(
        pipette,
        sourceSolutionWell,
        samples,
        volume,
        1,
        height_offset,
        keep_tip=keep_tip,
    )


def getOmnistainerWellsList(omnistainer, num_samples):
    sample_chambers = []

    if len(omnistainer.wells_by_name()) < num_samples:
        raise Exception("number of wells in the Omni-Stainer less than num_samples")

    wellslist = list(omnistainer.wells_by_name().keys())
    wellslist = wellslist[1: num_samples + 1]

    for well in wellslist:
        sample_chambers.append(omnistainer.wells_by_name()[well])

    print("omnistainer.wells_by_name are:")
    print(omnistainer.wells_by_name())
    print("sample_chambers are:")
    print(sample_chambers)
    return sample_chambers


def mix(pipette, sourceSolutionWell, volume, num_repeats):
    if not pipette.has_tip:
        pipette.pick_up_tip()

    for i in range(0, num_repeats):
        pipette.aspirate(volume, sourceSolutionWell, rate=2)
        pipette.dispense(volume, sourceSolutionWell, rate=2)

    pipette.drop_tip()



def moveShutter(protocol, pipette, covered_lbwr, keep_tip, use_tip, rate, repeats, top_offset, move_open):
    if move_open:
        protocol.comment("opening the shutter")
    else:
        protocol.comment("closing the shutter")

    well1 = covered_lbwr.wells()[len(covered_lbwr.wells()) - 2]
    well2 = covered_lbwr.wells()[len(covered_lbwr.wells()) - (1 if move_open else 3)]

    if use_tip:
        if not pipette.has_tip:
            pipette.pick_up_tip()
        loc1 = well1.bottom(0)
        loc2 = well2.bottom(0)
    else:
        if pipette.has_tip:
            pipette.drop_tip()
        loc1 = well1.top(top_offset)
        loc2 = well2.top(top_offset)

    pipette.move_to(loc1)

    speed = pipette.default_speed

    pipette.default_speed = speed*rate

    for i in range(repeats):
        for l in [loc1, loc2]:
            pipette.move_to(l, force_direct=True)

    pipette.default_speed = speed

    if use_tip and not keep_tip:
        pipette.drop_tip()

def openShutter(protocol, pipette, covered_lbwr, keep_tip=False, use_tip=False, rate=1, repeats=2, top_offset=-12):
    moveShutter(protocol, pipette, covered_lbwr, keep_tip, use_tip, rate, repeats, top_offset, move_open=True)


def closeShutter(protocol, pipette, covered_lbwr, keep_tip=False, use_tip=False, rate=1, repeats=2, top_offset=-12):
    moveShutter(protocol, pipette, covered_lbwr, keep_tip, use_tip, rate, repeats, top_offset, move_open=False)
    protocol.home()


def apply_and_incubate(
        protocol,
        pipette,
        source,
        reagent_name,
        target_wells,
        volume,
        step_repeats,
        incubation_time,
        dispense_repeats=1,
        puncture=True,
        new_tip='once'
):
    step_repeats = int(step_repeats)  # Ensure step_repeats is an integer

    if puncture:
        puncture_wells(pipette, source)

    pipette.flow_rate.aspirate = default_flow_rate * well_flow_rate
    pipette.flow_rate.dispense = default_flow_rate * sample_flow_rate

    one_to_many = False
    # determining if a source is a single well or a list of wells
    try:
        iter(source)
        if len(source) != len(target_wells):
            raise Exception(
                "the number of source wells ({}) doesn't match the number of target wells ({})".format(
                    len(source), len(target_wells)
                )
            )
    except TypeError:
        one_to_many = True

    for i in range(step_repeats):
        if i == 0:
            protocol.comment("applying " + reagent_name)
        else:
            protocol.comment("applying " + reagent_name + " repeat #" + str(i + 1))

        if one_to_many:
            for i in range(dispense_repeats):
                if (i > 0) and not testmode: protocol.delay(minutes=1, msg="1 min delay before repeat applications")
                # pipette.distribute(
                #     volume,
                #     source,
                #     target_wells,
                #     new_tip=new_tip,
                #     disposal_volume=0,
                #     blowout=False
                # )
                pipette.transfer(
                    volume,
                    source,
                    target_wells,
                    new_tip=new_tip,
                    disposal_volume=0,
                    blowout=False
                )
        else:
            for i in range(dispense_repeats):
                if (i > 0) and not testmode: protocol.delay(minutes=1, msg="1 min delay before repeat applications")
                pipette.transfer(
                    volume,
                    source,
                    target_wells,
                    new_tip=new_tip,
                    disposal_volume=0,
                    blowout=False
                )
        protocol.home()
        if testmode:
            protocol.comment("TEST MODE!!! Incubation skipped")
        else:
            protocol.delay(minutes=int(incubation_time), msg=reagent_name + " incubation")
# # 20250303 apply_and_incubate^
#
# def apply_and_incubate(
#         protocol,
#         pipette,
#         source,
#         reagent_name,
#         target_wells,
#         volume,
#         step_repeats,
#         incubation_time,
#         dispense_repeats=1,
#         puncture=True,
#         new_tip='once'
# ):
#     step_repeats = int(step_repeats)
#
#     if puncture:
#         puncture_wells(pipette, source)
#
#     pipette.flow_rate.aspirate = 100
#     pipette.flow_rate.dispense = 30
#
#     one_to_many = False
#     try:
#         iter(source)
#         if len(source) != len(target_wells):
#             raise Exception(f"Mismatch: {len(source)} source wells vs {len(target_wells)} target wells")
#     except TypeError:
#         one_to_many = True
#
#     for i in range(step_repeats):
#         protocol.comment(f"Applying {reagent_name} {'repeat #' + str(i + 1) if i > 0 else ''}")
#
#         if one_to_many:
#             for _ in range(dispense_repeats):
#                 if not testmode: protocol.delay(seconds=1)
#                 # pipette.distribute(volume, source, target_wells, new_tip=new_tip, disposal_volume=0, blowout=False)
#                 # pipette.transfer(volume, source, target_wells, new_tip=new_tip, disposal_volume=0, blowout=False)
#                 pipette.transfer(volume, source, target_wells, new_tip=new_tip, disposal_volume=0,
#                                 blowout=False)
#         else:
#             for _ in range(dispense_repeats):
#                 if not testmode: protocol.delay(seconds=1)
#                 pipette.transfer(volume, source, target_wells, new_tip=new_tip, disposal_volume=0, blowout=False)
#
#         if pipette.has_tip:  # Check before calling touch_tip() & blow_out()
#             pipette.blow_out(target_wells[0].bottom(2))
#             pipette.touch_tip(v_offset=-2)  # Touch tip to remove excess liquid
#             pipette.move_to(target_wells[0].top())  # Retract slightly before moving
#
#         if testmode:
#             protocol.comment("TEST MODE: Incubation skipped")
#         else:
#             protocol.delay(minutes=int(incubation_time), msg=f"{reagent_name} incubation")
#
def safe_delay(protocol, *args, **kwargs):
    if testmode:
        protocol.delay(seconds=5, msg="TEST MODE delay: " + kwargs.get('msg',""))
    else:
        protocol.delay(*args, **kwargs)

def distribute_between_samples(
        pipette,
        sourceSolutionWell,
        samples,
        volume,
        num_repeats=1,
        keep_tip=False
):

    if not pipette.has_tip:
        pipette.pick_up_tip()

    for i in range(num_repeats):
        pipette.distribute(volume, sourceSolutionWell, samples, new_tip='Never', disposal_volume=0)

    if not keep_tip:
        pipette.drop_tip()


def lift_coverpads(pipette, sample_chambers, z_offset = -2.85, rate = 0.01, reps = 3):
    for s in sample_chambers:
        pipette.move(s.bottom(0))
        for i in range(reps):
            pipette.move(s.bottom(z_offset) , rate = rate)
            pipette.move(s.bottom(0)        , rate = rate)

def set_gantry_speeds(protocol, XYrate, Zrate):
    protocol.max_speeds.update({
        'X': (600 * XYrate),
        'Y': (400 * XYrate),
        'Z': (125 * Zrate),
        'A': (125 * Zrate),
    })

    speed_max = max(protocol.max_speeds.values())

    for instr in protocol.loaded_instruments.values():
        instr.default_speed = speed_max


## From StainWorks*

### END VERAO GLOBAL
metadata = {
    'protocolName': 'CST SignalStar v2.18 - Round 1 PD1 Stain',
    'author': 'Parhelia Bio <info@parheliabio.com>',
    'description': 'CST SignalStar v2.16, DAPI repeatable, 6 amp cycles, configurable runtime parameters within opentrons app',
    'apiLevel': '2.18'
}


####################MODIFIABLE RUN PARAMETERS#########################
def add_parameters(parameters):
    parameters.add_str(
        variable_name="omnistainer_type",
        display_name="Staining module type",
        choices=[
            {"display_name": "S12 slide stainer on deck/RT", "value": "omni_stainer_s12_slides"},
            {"display_name": "S12 slide stainer on Temp Mod",
             "value": "omni_stainer_s12_slides_with_thermosheath_on_coldplate"},
            {"display_name": "C12 coverslip stainer on deck", "value": "omni_stainer_c12_cslps"},
        ],
        default="omni_stainer_s12_slides_with_thermosheath_on_coldplate"
    )

    parameters.add_int(
        variable_name="num_samples",
        display_name="Number of samples",
        description="Number of input tissue samples",
        default=4,
        minimum=1,
        maximum=12
    )

    parameters.add_int(
        variable_name="wash_volume",
        display_name="Wash volume",
        default=150,
        minimum=100,
        maximum=300,
        unit="µL"
    )

    parameters.add_int(
        variable_name="ab_volume",
        display_name="Reagent/Antibody Volume",
        default=120,
        minimum=100,
        maximum=300,
        unit="µL"
    )

    parameters.add_int(
        variable_name="room_temp",
        display_name="Room temperature (C)",
        default=22,
        minimum=20,
        maximum=25,
        unit="°C"
    )

    parameters.add_bool(
        variable_name="storage_mode",
        display_name="Storage mode (hold at 4C)?",
        description="Toggle On/Off to do section",
        default=False
    )

    parameters.add_float(
        variable_name="sample_flow_rate",
        display_name="Sample dispense flow rate",
        description="Use 0.4 for chamfered/0.2 for regular coverpads, 0.05 for imaging coverpads/coverslips",
        default=0.4,
        minimum=0.05,
        maximum=0.5
    )

    parameters.add_int(
        variable_name="buffers_plate_position",
        display_name="Deck Location: Buffers Plate",
        default=7,
        minimum=1,
        maximum=12
    )

    parameters.add_int(
        variable_name="DAPI_dispense_repeats",
        display_name="DAPI dispense repeats",
        default=2,
        minimum=1,
        maximum=10
    )

    parameters.add_int(
        variable_name="reagents_plate_position",
        display_name="Deck Location: Reagent Plate",
        default=6,
        minimum=1,
        maximum=12
    )

    parameters.add_int(
        variable_name="omnistainer_position",
        display_name="Deck Location: Stainer Module",
        default=1,
        minimum=1,
        maximum=9
    )
    parameters.add_int(
        variable_name="tiprack_300_1_position",
        display_name="Deck Location: tip rack 1",
        default=8,
        minimum=1,
        maximum=12
    )
    parameters.add_int(
        variable_name="tiprack_300_2_position",
        display_name="Deck Location: tip rack 2",
        default=9,
        minimum=1,
        maximum=12
    )

    parameters.add_int(
        variable_name="tiprack_300_3_position",
        display_name="Deck Location: tip rack 3",
        default=10,
        minimum=1,
        maximum=12
    )

    parameters.add_int(
        variable_name="tiprack_300_1_starting_pos",
        display_name="Tip Rack 1 Start Position",
        default=1,
        minimum=1,
        maximum=84
    )

    parameters.add_str(
        variable_name="tip_type",
        display_name="Tip type",
        choices=[
            {"display_name": "300 µL", "value": "opentrons_96_tiprack_300ul"},
            {"display_name": "200 µL filtered", "value": "opentrons_96_filtertiprack_200ul"},
        ],
        default="opentrons_96_tiprack_300ul"
    )

    parameters.add_str(
        variable_name="pipette_location",
        display_name="P300 Pipette Mounting",
        choices=[
            {"display_name": "Left", "value": "left"},
            {"display_name": "Right", "value": "right"},
        ],
        default="left"
    )

    parameters.add_str(
        variable_name="pipette_type",
        display_name="P300 Pipette Type",
        choices=[
            {"display_name": "P300 Single-channel (GEN2)", "value": "p300_single_gen2"},
            {"display_name": "P300 Single-channel (GEN1)", "value": "p300_single"}
        ],
        default="p300_single_gen2"
    )
    parameters.add_bool(
        variable_name="double_add",
        display_name="Double Addition?",
        description="Toggle On/Off to perform double addition of reagents",
        default=False
    )

    parameters.add_int(
        variable_name="wash_incubation",
        display_name="Wash Incubation Time",
        description="Time in minutes for wash incubation",
        default=5,
        minimum=1,
        maximum=30,
        unit="min"
    )

    # parameters.add_bool(
    #     variable_name="testmode",
    #     display_name="Test mode? (All delays reduced to 5 sec)",
    #     default=False
    # )

### VERAO VAR NAME='Test mode (all delays reduced to 30s)' TYPE=BOOLEAN
testmode = False




def run(protocol: protocol_api.ProtocolContext):
    #############EXTRACTING RUNTIME VARIABLES################################

    global sample_flow_rate

    omnistainer_type = protocol.params.omnistainer_type
    num_samples = protocol.params.num_samples
    wash_volume = protocol.params.wash_volume
    ab_volume = protocol.params.ab_volume
    wash_incubation = int(
        protocol.params.wash_incubation)  # Ensure integer
    DAPI_dispense_repeats = int(
        protocol.params.DAPI_dispense_repeats)  # Ensure integer
    room_temp = protocol.params.room_temp
    storage_mode = protocol.params.storage_mode
    # testmode = protocol.params.testmode
    sample_flow_rate = protocol.params.sample_flow_rate
    double_add = protocol.params.double_add


    tiprack_300_1_starting_pos = protocol.params.tiprack_300_1_starting_pos

    tip_type = protocol.params.tip_type
    pipette_location = protocol.params.pipette_location
    pipette_type = protocol.params.pipette_type

    labwarePositions = Object()
    labwarePositions.buffers_plate = protocol.params.buffers_plate_position
    labwarePositions.reagents_plate = protocol.params.reagents_plate_position
    labwarePositions.omnistainer = protocol.params.omnistainer_position
    labwarePositions.tiprack_300_1 = protocol.params.tiprack_300_1_position
    labwarePositions.tiprack_300_2 = protocol.params.tiprack_300_2_position
    labwarePositions.tiprack_300_3 = protocol.params.tiprack_300_3_position

    ###########################LABWARE SETUP#################################

    if 'thermosheath' in omnistainer_type and labwarePositions.omnistainer > 9:
        raise Exception(
            "Omni-Stainer module with a thermal sheath on cannot be placed in the last row of the deck because the shutter ear will be unreachable by the pipette due to the gantry travel limits")

    if 'coldplate' in omnistainer_type:
        temp_mod = ColdPlateSlimDriver(protocol)

    omnistainer = protocol.load_labware(omnistainer_type, labwarePositions.omnistainer, 'OmniStainer')
    sample_chambers = getOmnistainerWellsList(omnistainer, num_samples)

    tiprack_300_1 = protocol.load_labware(tip_type, labwarePositions.tiprack_300_1, 'tiprack 1 - 200/300ul')
    tiprack_300_2 = protocol.load_labware(tip_type, labwarePositions.tiprack_300_2, 'tiprack 2 - 200/300ul')
    tiprack_300_3 = protocol.load_labware(tip_type, labwarePositions.tiprack_300_3, 'tiprack 3 - 200/300ul')  # Load third tip rack

    pipette = protocol.load_instrument(pipette_type, pipette_location, tip_racks=[tiprack_300_1, tiprack_300_2, tiprack_300_3])
    pipette.flow_rate.dispense = default_flow_rate
    pipette.flow_rate.aspirate = default_flow_rate
    pipette.starting_tip = tiprack_300_1.wells()[tiprack_300_1_starting_pos - 1]

    trough12 = protocol.load_labware('parhelia_12trough', labwarePositions.buffers_plate, '12-trough buffers reservoir')
    buffer_wells = trough12.wells_by_name()

    dH2O_wells = buffer_wells['A1']
    TBST_0_1X_pre_staining = buffer_wells['A2']
    TBST_0_1X_amp1 = buffer_wells['A3']
    TBST_0_1X_amp2 = buffer_wells['A4']
    TBST_1X_wells = buffer_wells['A5']

    reagents_plate = protocol.load_labware('nest_96_wellplate_2ml_deep', labwarePositions.reagents_plate,
                                           '2mL deep-well plate')
    reagent_wells = reagents_plate.wells_by_name()

    staining_solution_wells = reagent_wells['A2']
    NBF_wells = reagent_wells['A3']
    ligation_wells = reagent_wells['A4']
    DAPI_wells = reagent_wells['A5']

    amp1_well_1 = reagent_wells['B1']
    amp1_well_2 = reagent_wells['B2']
    amp1_well_3 = reagent_wells['B3']
    amp1_well_4 = reagent_wells['B4']
    amp1_well_5 = reagent_wells['B5']
    amp1_well_6 = reagent_wells['B6']

    amp2_well_1 = reagent_wells['C1']
    amp2_well_2 = reagent_wells['C2']
    amp2_well_3 = reagent_wells['C3']
    amp2_well_4 = reagent_wells['C4']
    amp2_well_5 = reagent_wells['C5']
    amp2_well_6 = reagent_wells['C6']
    
    primary_antibody_wells = reagent_wells['E1']
    secondary_antibody_wells = reagent_wells['E2']
    secondary_blocking_wells = reagent_wells['E3']
    
    """
    CST SignalStar Protocol for the Parhelia OmniStainer (Opentrons OT-2)
    """
    num_reps = 2 if double_add else 1

    protocol.comment("CST SignalStar Staining")

    if 'thermosheath' in omnistainer_type:
        openShutter(protocol, pipette, omnistainer)
    # Step 1: dH2O Wash
    protocol.comment("dH2O Wash")
    apply_and_incubate(protocol, pipette, dH2O_wells, "dH2O", sample_chambers, wash_volume, 2.0, wash_incubation,
                       dispense_repeats=2)
    
    # Step 2: 0.1X TBST Wash
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST Pre-Staining", sample_chambers,
                       wash_volume, 1.0, wash_incubation, dispense_repeats=2)
    
    # Step 3: Primary Antibody Solution
    protocol.comment("Applying Primary Antibody Solution")
    apply_and_incubate(protocol, pipette, primary_antibody_wells, "Primary Antibody", sample_chambers,
                       ab_volume, 1, 40)

    # Step 4: 0.1X TBST Wash
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST Pre-Staining", sample_chambers,
                       wash_volume, 1.0, wash_incubation, dispense_repeats=2)
    
    # Step 5: Secondary Antibody Solution
    protocol.comment("Applying Secondary Antibody Solution")
    apply_and_incubate(protocol, pipette, secondary_antibody_wells, "Secondary Antibody", sample_chambers,
                       ab_volume, 1, 40)
    
    # Step 6: 0.1X TBST Wash
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST Pre-Staining", sample_chambers,
                       wash_volume, 1.0, wash_incubation, dispense_repeats=2)
    
    # Step 7: Secondary Blocking Solution
    protocol.comment("Applying Blocking Solution")
    apply_and_incubate(protocol, pipette, secondary_blocking_wells, "Blocking Solution", sample_chambers,
                       ab_volume, 1, 40)
    
    # Step 8: 10% NBF Fixation
    apply_and_incubate(protocol, pipette, NBF_wells, "10% NBF Fixation", sample_chambers, ab_volume, 2.0,
                       wash_incubation, dispense_repeats=2)

    # Step 9: Pre-Staining TBST Wash
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST Pre-Staining", sample_chambers,
                       wash_volume, 1.0, wash_incubation, dispense_repeats=2)

    # Step 10-11: Staining Solution
    protocol.comment("Applying Staining Solution")
    apply_and_incubate(protocol, pipette, staining_solution_wells, "SignalStar Imaging Solution", sample_chambers,
                       ab_volume, 1, 40)

    # Step 12: 1X TBST Wash
    apply_and_incubate(protocol, pipette, TBST_1X_wells, "1X TBST", sample_chambers, wash_volume, 1.0,
                       wash_incubation, dispense_repeats=2)

    # Step 13: 1X TBST Incubation
    safe_delay(protocol, minutes=5, msg="1X TBST Incubation")

    # Step 14-15: 1X TBST Wash
    apply_and_incubate(protocol, pipette, TBST_1X_wells, "1X TBST", sample_chambers, wash_volume, 2.0,
                       wash_incubation, dispense_repeats=2)

    # Step 16-17: 10% NBF Fixation
    apply_and_incubate(protocol, pipette, NBF_wells, "10% NBF Fixation", sample_chambers, ab_volume, 2.0,
                       wash_incubation, dispense_repeats=2)

    # Step 18: 10% NBF Incubation
    safe_delay(protocol, minutes=5, msg="10% NBF Incubation")

    # Proceed to amplification cycles
    amplification_rounds = 6
    incubation_times = [8, 16, 8, 16, 8, 16]

    amp1_wells = [amp1_well_1, amp1_well_2, amp1_well_3, amp1_well_4, amp1_well_5, amp1_well_6]
    amp2_wells = [amp2_well_1, amp2_well_2, amp2_well_3, amp2_well_4, amp2_well_5, amp2_well_6]

    for round_num in range(6):
        protocol.comment(f"Starting Amplification Round {round_num + 1}")

        apply_and_incubate(protocol, pipette, amp1_wells[round_num], f"Amp Solution 1 - Round {round_num + 1}",
                           sample_chambers, ab_volume, 1, 0, new_tip='always')
        safe_delay(protocol, minutes=incubation_times[round_num], msg=f"Amp 1 Round {round_num + 1} Incubation")
        apply_and_incubate(protocol, pipette, TBST_0_1X_amp1, "0.1X TBST Amp 1", sample_chambers, wash_volume, 2.0,
                           wash_incubation, dispense_repeats=2)

        apply_and_incubate(protocol, pipette, amp2_wells[round_num], f"Amp Solution 2 - Round {round_num + 1}",
                           sample_chambers, ab_volume, 1, 0, new_tip='always')
        safe_delay(protocol, minutes=incubation_times[round_num], msg=f"Amp 2 Round {round_num + 1} Incubation")
        apply_and_incubate(protocol, pipette, TBST_0_1X_amp2, "0.1X TBST Amp 2", sample_chambers, wash_volume, 2.0,
                           wash_incubation, dispense_repeats=2)

    # Ligation Step
    protocol.comment("Starting Ligation Step")
    apply_and_incubate(protocol, pipette, ligation_wells, "SignalStar Ligation Solution", sample_chambers,
                       ab_volume, 1, 0)
    safe_delay(protocol, minutes=20, msg="Ligation Incubation")
    protocol.comment("Starting Slow Wash")
    sample_flow_rate = 0.1
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST", sample_chambers, wash_volume, 2,
                       wash_incubation, dispense_repeats=2)
    protocol.comment("Starting Normal Wash")
    sample_flow_rate = protocol.params.sample_flow_rate
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST", sample_chambers, wash_volume, 2,
                       wash_incubation, dispense_repeats=2)

    # DAPI Staining Step
    protocol.comment("Applying DAPI Stain")
    apply_and_incubate(protocol, pipette, DAPI_wells, "DAPI", sample_chambers, ab_volume, 1, 0, DAPI_dispense_repeats)
    safe_delay(protocol, minutes=20, msg="DAPI Incubation")
    apply_and_incubate(protocol, pipette, TBST_0_1X_pre_staining, "0.1X TBST", sample_chambers, wash_volume, 2,
                       wash_incubation, dispense_repeats=2)

    if storage_mode and 'thermosheath' in omnistainer_type:
        closeShutter(protocol, pipette, omnistainer)
        temp_mod.set_temp(4)
        protocol.pause("Storing at 4C - hit resume to turn the temp module off")
        temp_mod.temp_off()

        protocol.comment("Protocol Complete.")

