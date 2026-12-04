"""
This will set up a Parhelia Omni Stainer Protocol using the Opentrons OT-2 robot.
Done in Gaorav Gupta's lab.
Author: Dennis Simpson
Address:    University of North Carolina at Chapel Hill
            Lineberger Comprehensive Cancer Center
            Chapel Hill, NC 27599
email: dennis@email.unc.edu
Copyright:  2027
"""

from opentrons import protocol_api
from collections import defaultdict
from types import SimpleNamespace
from contextlib import suppress
import serial
import time
import math
import datetime
import csv
import os
import platform
# import Tool_Box as ToolBox

# metadata
metadata = {
    'protocolName': 'ImmunoFluorescence v0.2.0',
    'author': 'Dennis Simpson <dennis@email.unc.edu>',
    'description': 'Run a Parhelia Omni Stainer Protocol'
    }

# requirements
requirements = {"robotType": "OT-2", "apiLevel": "2.28"}


def add_parameters(parameters):
    """
    Parse the TSV file and fill in some parameter information.  This is duplicated from Utilities.  I don't know
    another method to pass the information when on the robot.

    @param parameters:
    """

    sample_parameters, args = Utilities(parameters).parse_sample_template()

    # We have limited space for the run_label.  To make sure the label is unique,
    # I use the unix timestamp for the run_date.
    run_date = datetime.datetime.today().strftime("%f")
    if "Illumina_Dual_Indexing" in args.Template:
        run_type = "Dual_Indexing"
    else:
        run_type = args.Template.split(" ")[1]

    # This is used by the Opentrons app to make each run unique.
    parameters.add_str(
        variable_name="run_label",
        display_name="{} {} {}".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "Run Label", "value": "{} {} {}".format(run_type, args.User, run_date)},],
        default="{} {} {}".format(run_type, args.User, run_date),
    )

    parameters.add_str(
        variable_name="left_pipette",
        display_name="Left Pipette".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "P20 Single Gen2", "value": "p20_single_gen2"},
            {"display_name": "P300 Single Gen2", "value": "p300_single_gen2"},],
        default="p300_single_gen2",
    )

    parameters.add_str(
        variable_name="right_pipette",
        display_name="Right Pipette".format(run_type, args.User, run_date),
        choices=[
            {"display_name": "P20 Single Gen2", "value": "p20_single_gen2"},
            {"display_name": "P300 Single Gen2", "value": "p300_single_gen2"},],
        default="p20_single_gen2",
    )


def select_p300_pipette(protocol, left_pipette, right_pipette):
    """
    Selects the p300 pipette based on the protocol parameters.

    :param protocol: The protocol context.
    :param left_pipette: The left pipette object.
    :param right_pipette: The right pipette object.
    :return: The selected p300 pipette.
    """
    if protocol.params.left_pipette == "p300_single_gen2":
        return left_pipette
    else:
        return right_pipette


def run(protocol: protocol_api.ProtocolContext):

    cold_plate = False
    protocol.comment(protocol.params.run_label)
    protocol.set_rail_lights(True)

    """
    Parse the parameter file and initialize the protocol.
    """
    #Parse the parameter file into an object.
    utility = Utilities(protocol)
    sample_parameters, args = utility.parse_sample_template()

    # Create dictionary to store liquid volume information
    liquid_dict = {}
    for i in range(1, 11):
        slot = str(i)
        for row in ["A", "B", "C", "D"]:
            for col in range(1, 6):
                well = row+str(col)
                liquid_dict[slot, well] = ["", 0, 0]

    liquid_dict[args.BufferReservoirSlot, args.FixativeSourceWell] = ["Fixative", int(args.FixativeWellVolume),0]
    liquid_dict[args.BufferReservoirSlot, args.PermeabilizingBufferWell] = ["Permeabilizing Buffer", int(args.PermeabilizingBufferWellVolume), 0]
    liquid_dict[args.BufferReservoirSlot, args.WashBufferWell] = ["Wash Buffer", int(args.WashBufferWellVolume), 0]

    """ Get everything sorted"""
    sample_wells = []
    primary_antibody_wells = []
    secondary_antibody_wells = []
    for sample_well, sample in sample_parameters.items():
        sample_wells.append(sample_well)
        primary_antibody_target, secondary_antibody_target = sample[2].split(',')
        primary_antibody_info = getattr(args, "Target_{}".format(primary_antibody_target), "")
        secondary_antibody_info= getattr(args, "Target_{}".format(secondary_antibody_target), "")
        primary_antibody_wells.append(primary_antibody_info[1])
        secondary_antibody_wells.append(secondary_antibody_info[1])

        liquid_dict[args.AntibodySourceSlot, primary_antibody_info[1]] = [primary_antibody_info[0], int(float(primary_antibody_info[2])), 0]
        liquid_dict[args.AntibodySourceSlot, secondary_antibody_info[1]] = [secondary_antibody_info[0], int(float(secondary_antibody_info[2])), 0]

    # Keys for labware dictionary are the slot numbers.
    labware = utility.labware_parsing()

    # Tip racks are lists.
    left_tipracks, right_tipracks = utility.tipracks

    # Initialize Pipettes and Load Tipboxes
    left_pipette = protocol.load_instrument(protocol.params.left_pipette, 'left', tip_racks=left_tipracks)
    right_pipette = protocol.load_instrument(protocol.params.right_pipette, 'right', tip_racks=right_tipracks)

    # Set the location of the first tip in the tipboxes.
    with suppress(IndexError):
        left_pipette.starting_tip = left_tipracks[0].wells_by_name()[args.LeftPipetteFirstTip.upper()]
    with suppress(IndexError):
        right_pipette.starting_tip = right_tipracks[0].wells_by_name()[args.RightPipetteFirstTip.upper()]

    # Make sure we know which pipette is which.  This protocol uses the p300 pipette only.
    p300_pipette = select_p300_pipette(protocol, left_pipette, right_pipette)

    # Turn off rail lights for actual run.
    if not protocol.is_simulating():
        protocol.set_rail_lights(False)

    """
    A1 of the Omni Stainer is always the shutter well.  Not sure if this is correct.  Parhelia code uses D1, D2, D3.
    D2 to D3 is open.  D2 to D1 is close.  Must be some slack in this movement.  If shutter is at D3, how can the 
    pipette go to D2 and move to D1?  A1 appears to not be used.
    Sample wells are A2, A3, A4, A5, B1, B2, B3, B4, C1, C2, C3, and C4.
    """


    # Find Omni Stainer, check if it is on the Cold Plate, initialize Cold Plate temperature
    for k in labware:
        key = str(k)
        deckstuff = labware[key]
        if "Thermal Sheath" in str(deckstuff):
            protocol.comment("Omni Stainer is Using Cold Plate")
            cold_plate = True
            omnistainer = deckstuff
            omnistainer_slot = key
            temp_mod = ColdPlateSlimDriver(protocol, testmode=utility.to_bool(args.TestMode))
            protocol.comment("Cold Plate Temperature Set to {} C".format(args.RunTemperature))
            temp_mod.set_temp(int(args.RunTemperature))
            protocol.comment("Opening Cold Plate Shutter")
            move_shutter(protocol, p300_pipette, omnistainer, move_open=True)

    # Step 1
    protocol.comment("{} for {} minutes".format(args.Step1, args.FixationTime))
    source_wells = [args.FixativeSourceWell]*len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step1,
        pipette=p300_pipette,
        new_tip=False,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.FixativeDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.FixationTime),
        step_repeats=None
        )

    # Step 2
    protocol.comment("{} with {} uL buffer".format(args.Step2, args.PermeabilizingBufferDispenseVolume))
    source_wells = [args.PermeabilizingBufferWell] * len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step2,
        pipette=p300_pipette,
        new_tip=True,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.PermeabilizingBufferDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.PermeabilizingBufferIncubationTime),
        step_repeats=None
        )

    # Step 3
    protocol.comment("{} Samples with {} uL buffer".format(args.Step3, args.WashBufferDispenseVolume))
    source_wells = [args.WashBufferWell] * len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step3,
        pipette=p300_pipette,
        new_tip=False,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.WashBufferDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=None,
        step_repeats=None
        )

    # Step 4
    protocol.comment("{} with {} uL buffer".format(args.Step4, args.BlockingBufferDispenseVolume))
    source_wells = [args.BlockingBufferWell] * len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step4,
        pipette=p300_pipette,
        new_tip=False,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.BlockingBufferDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.BlockingBufferIncubationTime),
        step_repeats=None
        )

    # Step 5
    protocol.comment("{}".format(args.Step5))
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step5,
        pipette=p300_pipette,
        new_tip=True,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.AntibodyDispenseVolume),
        source_slot=args.AntibodySourceSlot,
        source_wells=primary_antibody_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.AntibodyIncubationTime),
        step_repeats=None
        )

    # Step 6
    protocol.comment("{} with {} uL buffer".format(args.Step6, args.WashBufferDispenseVolume))
    source_wells = [args.WashBufferWell] * len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step6,
        pipette=p300_pipette,
        new_tip=False,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.WashBufferDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.AntibodyWashDelay),
        step_repeats=int(args.AntibodyWashRepeat)
    )

    # Step 7
    protocol.comment("{}".format(args.Step7))
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step7,
        pipette=p300_pipette,
        new_tip=True,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.AntibodyDispenseVolume),
        source_slot=args.AntibodySourceSlot,
        source_wells=secondary_antibody_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.AntibodyIncubationTime),
        step_repeats=None
        )

    # Step 8
    protocol.comment("{} with {} uL buffer".format(args.Step8, args.WashBufferDispenseVolume))
    source_wells = [args.WashBufferWell] * len(sample_wells)
    liquid_dict = utility.distribute_reagents(
        step_name=args.Step8,
        pipette=p300_pipette,
        new_tip=False,
        volume_in_reservoir=liquid_dict,
        dispense_vol=int(args.WashBufferDispenseVolume),
        source_slot=args.BufferReservoirSlot,
        source_wells=source_wells,
        destination_slot=omnistainer_slot,
        destination_wells=sample_wells,
        reagent_incubation_time=int(args.AntibodyWashDelay),
        step_repeats=int(args.AntibodyWashRepeat)
    )

    if protocol.is_simulating() and platform.system() == "Windows":
        for key, value in liquid_dict.items():
            if value[0]:
                reagent_used = value[2]
                reagent_provided = value[1]
                reagent_name = value[0]
                print("{}: Used {} uL of {} uL provided".format(reagent_name, reagent_used, reagent_provided))

    # If we are using the Cold Plate, change the temperature and hold when the protocol is complete.
    if cold_plate:
        protocol.comment("Closing Cold Plate Shutter")
        move_shutter(protocol, p300_pipette, omnistainer, move_open=False)
        temp_mod.set_temp(int(args.HoldTemperature))
        protocol.pause("Program Complete. Holding Samples at {} C.".format(args.HoldTemperature))
        temp_mod.temp_off()


def move_shutter(
        protocol,
        pipette,
        covered_lbwr,
        move_open):

    use_tip = False
    keep_tip = False
    rate = 1
    repeats = 2
    top_offset = -12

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


class ColdPlateSlimDriver:
    def __init__(
            self,
            protocol_context,
            testmode,
            temp_mode_number=0,
            max_temp_lag=0,
            heating_rate_deg_per_min=100,
            cooling_rate_deg_per_min=100,
    ):
        self.testmode = testmode
        self.simulation = protocol_context.is_simulating()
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
        if self.simulation:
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
        if self.testmode:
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
        if self.serial_object:
            self.serial_object.close()


class Utilities:
    def __init__(self, protocol):

        # TSV file location on OT-2
        tsv_file_path = "{0}var{0}lib{0}jupyter{0}notebooks{0}ProcedureFile.tsv".format(os.sep)
        self.on_ot2 = True
        # If not on the OT-2, get temp TSV file location on Windows Computers for simulation
        if not os.path.isfile(tsv_file_path):
            self.on_ot2 = False
            # tsv_file_path = "C:{0}Users{0}{1}{0}Documents{0}TempTSV.tsv".format(os.sep, os.getlogin())
            tsv_file_path = "C:{0}Users{0}{1}{0}Documents{0}Immunofluorescence_Test.tsv".format(os.sep, os.getlogin())

        self.parameter_file = tsv_file_path
        self.sample_dictionary = defaultdict(list)
        self.protocol = protocol
        self.args = None
        self.slot_list = \
            ["Slot1", "Slot2", "Slot3", "Slot4", "Slot5", "Slot6", "Slot7", "Slot8", "Slot9", "Slot10", "Slot11"]
        self.tipbox_dict = \
            {"p10_multi": "opentrons_96_tiprack_10ul", "p10_single": "opentrons_96_tiprack_10ul",
             "p20_single_gen2": ["opentrons_96_tiprack_20ul", "opentrons_96_filtertiprack_20ul"],
             "p300_single_gen2": ["opentrons_96_tiprack_300ul", "opentrons_96_filtertiprack_200ul"]
             }
        self._labware_dict = {}
        self._slot_dict = {}
        self._left_tiprack_list = []
        self._right_tiprack_list = []
        self.left_pipette = None
        self.right_pipette = None

    def dispense_reagent_mix(self, labware_dict, target_well_dict, target_info_dict, left_pipette, right_pipette):
        """
        This will dispense our master mixes into each well.

        @param target_info_dict:
        @param labware_dict:
        @param target_well_dict:
        @param left_pipette:
        @param right_pipette:
        @return:
        """

        sample_destination_labware = labware_dict[self.args.PCR_PlateSlot]

        # Dispense reagents into all wells
        reagent_aspirated = float(self.args.MasterMixPerRxn)

        for target in target_well_dict:
            reagent_slot = self.args.ReagentSlot
            if "Illumina_Dual_Indexing" in self.args.Template:
                reagent_source_well = self.args.PCR_ReagentWell
                reagent_well_vol = float(self.args.TotalReagentVolume)
            else:
                reagent_source_well = target_info_dict[int(target)][1]
                reagent_well_vol = float(target_info_dict[int(target)][2])

            target_well_list = target_well_dict[target]
            reagent_source_labware = labware_dict[reagent_slot]
            reagent_well_dia = reagent_source_labware[reagent_source_well].diameter

            reagent_pipette = \
                self.pipette_selection(left_pipette, right_pipette, float(self.args.MasterMixPerRxn))

            if "Illumina_Dual_Indexing" not in self.args.Template:
                #  If there is no reagent to pipette, then there should be no log entry.
                if target_info_dict[int(target)][1] == "0.0":
                    self.protocol.comment("\nDispensing {} target with {}"
                                          .format(target_info_dict[int(target)][1], reagent_pipette))
            else:
                self.protocol.comment("\nDispensing Master Mix with {}".format(reagent_pipette))

            for well in target_well_list:
                reagent_tip_height = self.res_tip_height(reagent_well_vol - reagent_aspirated, reagent_well_dia)
                self.pipette_reagents(reagent_pipette,
                                         reagent_source_labware[reagent_source_well].bottom(reagent_tip_height),
                                         sample_destination_labware[well], float(self.args.MasterMixPerRxn),
                                         NewTip=False, MixReaction=False, touch=True, MixVolume=None
                                         )

                reagent_aspirated += float(self.args.MasterMixPerRxn)

            # Drop any tips the pipettes might have.
            if "Illumina_Dual_Indexing" not in self.args.Template:
                self.drop_any_tips([left_pipette, right_pipette])
        self.drop_any_tips([left_pipette, right_pipette])

    @staticmethod
    def drop_any_tips(pipettes):
        for pipette in pipettes:
            try:
                if pipette.has_tip:
                    pipette.drop_tip()
            except AttributeError:
                pass

    def pipette_reagents(self, pipette, source_location, destination_location, volume, NewTip, MixReaction,
                         touch=False, MixVolume=None):
        """
        Generic function to dispense material into designated well.
        @param MixVolume:
        @param pipette:
        @param source_location:
        @param destination_location:
        @param volume:
        @param NewTip:
        @param MixReaction:
        @param touch:
        @return:
        """

        def tip_touch():
            pipette.touch_tip(radius=0.79, v_offset=-2, speed=10)

        if NewTip:
            if pipette.has_tip:
                pipette.drop_tip()

        if not pipette.has_tip:
            pipette.pick_up_tip()

        pipette.aspirate(volume, source_location, rate=0.75)
        if touch:
            tip_touch()

        pipette.dispense(volume, destination_location, rate=0.75)

        if not MixReaction:
            pipette.blow_out()

        if MixReaction:
            v = float(self.args.PCR_Volume)
            if MixVolume:
                v = MixVolume
            vol = round(v * 0.65, ndigits=1)
            pipette.mix(repetitions=4, volume=vol, rate=2.0)
            pipette.blow_out()
            tip_touch()

        if touch:
            tip_touch()

        if NewTip:
            pipette.drop_tip()

        return pipette

    def res_tip_height(self, res_vol, well_dia):
        """
        Calculate the height of the liquid in a reservoir and return the value to set the pipette tip height.
        This works for both conical shapes and cylinders.
        @param res_vol:
        @param well_dia:
        @return:
        """
        cone_vol = self.labware_cone_volume(self.args.ReagentSlot)
        bottom_offset = float(self.args.BottomOffset)
        cone_height = (3 * cone_vol / (math.pi * ((well_dia / 2) ** 2)))

        if cone_vol > 500:
            offset = 11
            cone_offset = 5
        else:
            offset = 5
            cone_offset = 2

        if res_vol > cone_vol:
            height = ((res_vol - cone_vol) / (math.pi * ((well_dia / 2) ** 2))) - offset + cone_height
        else:
            height = (3 * res_vol / (math.pi * ((well_dia / 2) ** 2))) - cone_offset

        if height < bottom_offset:
            height = bottom_offset

        return round(height, ndigits=1)

    def labware_cone_volume(self, labware_slot):
        """
        Based on the labware and reservoir return the volume at which the cylinder shape transitions to the
        conical shape.

        @param labware_slot:
        @return:
        """
        cone_vol = 200
        labware = getattr(self.args, "Slot{}".format(labware_slot), "")

        if "_1.5ml" in labware:
            cone_vol = 415

        elif "_5000ul_" in labware:
            cone_vol = 1300

        return cone_vol

    @staticmethod
    def pipette_selection(left_pipette, right_pipette, volume):
        """
        Function to select a pipette based on expected volumes.  Will also adjust volume is pipette needs to pick up >1x
        @param left_pipette:
        @param right_pipette:
        @param volume:
        @return:
        """
        # ToDo: This will not run on a FLEX and is error prone.  Need to allow more pipettes
        pipette = ""
        if volume > 20:
            if "P300 Single-Channel GEN2" in str(right_pipette):
                pipette = right_pipette
            else:
                pipette = left_pipette
        elif volume <= 20:
            if "P20 Single-Channel GEN2" in str(left_pipette):
                pipette = left_pipette
            else:
                pipette = right_pipette

        return pipette

    def dispense_water(self, water_well_dict, left_pipette, right_pipette):
        """
        This will dispense water into any wells that require it in the PCR destination plate/tubes only.
        Water for dilutions is dispensed as needed.

        @param water_well_dict:
        @param left_pipette:
        @param right_pipette:
        @return:
        """

        # reagent_labware = self._labware_dict[self.args.ReagentSlot]
        sample_destination_labware = self._labware_dict[self.args.PCR_PlateSlot]
        '''
        bottom_offset = float(args.BottomOffset)
        cone_vol = Utilities.labware_cone_volume(args, reagent_labware)
        water_res_well_dia = reagent_labware[args.WaterResWell].diameter
        water_tip_height = Utilities.res_tip_height(float(args.WaterResVol), water_res_well_dia, cone_vol, bottom_offset)
        water_aspirated = 0
        '''

        destination_wells = []
        dispense_vol = []
        water_aspirated = 0

        for well in water_well_dict:
            destination_wells.append(sample_destination_labware[well])
            # destination_wells.append(well)
            dispense_vol.append(round(float(water_well_dict[well]), 2))
            water_aspirated += water_well_dict[well]

        water_aspirated = round(water_aspirated, 2)
        if min(dispense_vol) <= 9:
            volume = max(dispense_vol)
        else:
            volume = water_aspirated

        # Define the pipette for dispensing the water.
        water_pipette = self.pipette_selection(left_pipette, right_pipette, volume)
        self.protocol.comment("\nDistributing water with {} pipette".format(water_pipette))

        # Use custom distribute command to dispense water.
        self.distribute_reagents(water_pipette, destination_wells, dispense_vol)

        self.drop_any_tips([left_pipette, right_pipette])

        return water_aspirated

    def distribute_reagents(
            self,
            step_name,
            pipette,
            new_tip,
            volume_in_reservoir,
            dispense_vol,
            source_wells,
            source_slot,
            destination_slot,
            destination_wells,
            reagent_incubation_time=None,
            step_repeats=None
            ):

        """
        Dispense reagents using a custom distribute function.
        @param step_name
        @param pipette:
        @param volume_in_reservoir:
        @param dispense_vol:
        @source_wells:
        @source_slot:
        @param destination_slot:
        @param destination_wells:
        @param reagent_incubation_time:
        @param step_repeats

        """

        # ToDo: This needs work.
        p20_default_rate = 7.50
        p300_default_rate = 75.0

        p20_tips = False
        p200_tips = False
        p300_tips = False

        if "p300_single_gen2" in self.protocol.params.left_pipette and "P300 Single-Channel GEN2" in str(pipette):
            if any("300" in str(s) for s in self._left_tiprack_list):
                p300_tips = True
            elif any("200" in str(s) for s in self._left_tiprack_list):
                p200_tips = True
        elif "p20_single_gen2" in self.protocol.params.left_pipette and "P20 Single-Channel GEN2" in str(pipette):
            p20_tips = True
        elif "p300_single_gen2" in self.protocol.params.right_pipette and "P300 Single-Channel GEN2" in str(pipette):
            if any("300" in str(s) for s in self._left_tiprack_list):
                p300_tips = True
            elif any("200" in str(s) for s in self._left_tiprack_list):
                p200_tips = True
        elif "p20_single_gen2" in self.protocol.params.right_pipette and "P20 Single-Channel GEN2" in str(pipette):
            p20_tips = True

        if p20_tips:
            max_tip_vol = 19.0
        elif p200_tips:
            max_tip_vol = 195.0
        elif p300_tips:
            max_tip_vol = 300.0

        if "P300 Single-Channel GEN2" in str(pipette):
            # print("Distributing Water With P300 Single-Channel GEN2")
            # touch = False
            # r = 0.25
            # s = 10
            default_rate = p300_default_rate
            pipette.flow_rate.aspirate = 30
            pipette.flow_rate.dispense = 10
            pipette.flow_rate.blow_out = 50
            disposal_vol = 10

        elif "P20 Single-Channel GEN2" in str(pipette):
            print("Distributing Water With P20 Single-Channel GEN2")
            # p20 = True
            # touch = False
            # r = 0.80
            # s = 10
            default_rate = p20_default_rate
            pipette.flow_rate.aspirate = 6.5
            pipette.flow_rate.dispense = 5.0
            pipette.flow_rate.blow_out = 7.0
            disposal_vol = 2.0

        repeat_count = 0
        if not step_repeats:
            step_repeats = 1

            # Trying to keep the tip from being submerged in the source well liquid
        while repeat_count < step_repeats:
            repeat_count += 1
            for dest_well, source_well in zip(destination_wells, source_wells):
                if new_tip:
                    if pipette.has_tip:
                        pipette.drop_tip()

                if not pipette.has_tip:
                    pipette.pick_up_tip()
                text_well = source_well
                opentrons_source_well = self._labware_dict[source_slot][source_well]
                destination_well = self._labware_dict[destination_slot][dest_well]

                print("{} using source slot {}, source well {}".format(step_name, source_slot, source_well))

                volume_in_reservoir[source_slot, source_well][2] += dispense_vol

                # reagent_used += dispense_vol

                # Need to keep the volume in the tips below their max vol while dynamically changing the tip height.
                #  My hack to get a dispense like function that will keep the same tip
                if dispense_vol + disposal_vol <= max_tip_vol:
                    # water_res_vol = round(water_res_vol, 1)
                    # height = self.res_tip_height(volume_in_reservoir, opentrons_source_well.diameter)
                    aspirated_vol = dispense_vol + disposal_vol
                    pipette.aspirate(volume=aspirated_vol, location=opentrons_source_well)
                    pipette.dispense(volume=dispense_vol, location=destination_well)

                    pipette.blow_out(opentrons_source_well)

            if reagent_incubation_time:
                msg = "{} for {} minutes".format(step_name, reagent_incubation_time)
                print(msg)
                self.protocol.delay(minutes=int(reagent_incubation_time),msg=msg)

        # Reset flow rates to default values
        pipette.flow_rate.aspirate = default_rate
        pipette.flow_rate.dispense = default_rate
        pipette.flow_rate.blow_out = default_rate

        if pipette.has_tip:
            pipette.drop_tip()

        return volume_in_reservoir

    def move_shutter(
            self,
            pipette,
            covered_lbwr,
            keep_tip,
            use_tip,
            rate,
            repeats,
            top_offset,
            move_open
            ):

        if move_open:
            self.protocol.comment("opening the shutter")
        else:
            self.protocol.comment("closing the shutter")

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

        pipette.default_speed = speed * rate

        for i in range(repeats):
            for l in [loc1, loc2]:
                pipette.move_to(l, force_direct=True)

        pipette.default_speed = speed

        if use_tip and not keep_tip:
            pipette.drop_tip()

    @ property
    def tipracks(self):
        return self._left_tiprack_list, self._right_tiprack_list

    @ property
    def deck_layout(self):
        return self._labware_dict, self._slot_dict

    def labware_parsing(self):
        """
        Load labware from the deck into a dictionary using the slot numbers as keys.
        :return:
        """
        for i in range(11):
            labware = getattr(self.args, "{}".format(self.slot_list[i]))

            if labware:
                self._slot_dict[self.slot_list[i][4:]] = labware
                self._labware_dict[self.slot_list[i][4:]] = self.protocol.load_labware(labware, self.slot_list[i][4:])

                if labware in self.tipbox_dict[self.protocol.params.left_pipette]:
                    self._left_tiprack_list.append(self._labware_dict[self.slot_list[i][4:]])
                elif labware in self.tipbox_dict[self.protocol.params.right_pipette]:
                    self._right_tiprack_list.append(self._labware_dict[self.slot_list[i][4:]])
        return self._labware_dict

    def plate_layout(self, slot):
        """
        Define the destination layout for the reactions.  Can be 384-well, 96-well plate or 8-well strip tubes
        @return:
        """

        labware = self._slot_dict[slot]

        column_count = 0
        row_count = 0
        if "384_" in labware:
            column_count = 32
            row_count = 12
        elif "96_" or "8_well" or "ddpcr_plate" in labware:
            column_count = 12
            row_count = 8

        layout_data = defaultdict(list)
        plate_layout_by_column = []

        # This is the index when using strip tubes.
        column_index = [1, 3, 5, 7, 9, 11, 12]
        row_labels = \
            ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P", "Q", "R", "S", "T",
             "U", "V", "W", "X", "Y", "Z"]

        for c in range(column_count):

            if "8_well" in labware:
                # Strip tubes are in every other column.
                c = column_index[c]
            else:
                # Humans don't do well with 0-based labels.
                c += 1

            for r in range(row_count):
                layout_data[row_labels[r]] = [''] * column_count
                plate_layout_by_column.append("{}{}".format(row_labels[r], c))

        return plate_layout_by_column, layout_data

    def parse_sample_template(self):
        """
        Parse the TSV file and return data objects to run def.
        @return:
        """
        line_num = 0
        options_dictionary = defaultdict(str)
        index_file = list(csv.reader(open(self.parameter_file), delimiter='\t'))

        for line in index_file:
            if line_num == 0:
                options_dictionary["Version"] = line[1]
                options_dictionary["Template"] = line[0].strip("#")
            line_num += 1
            col_count = len(line)
            tmp_line = []
            sample_key = ""
            if col_count > 0 and "#" not in line[0] and len(line[0].split("#")[0]) > 0:
                # Skip any lines that are blank or comments.
                for i in range(5):
                    try:
                        line[i] = line[i].split("#")[0]  # Strip out end-of-line comments.
                    except IndexError:
                        continue

                    if i == 0 and "--" in line[0]:
                        key = line[0].strip('--')
                        key_value = line[1]

                        # ToDo:  This needs to be refactored to use a more robust method of parsing command line options.
                        if options_dictionary["Template"] != "Target_" in key or "PositiveControl_" in key:
                            try:
                                key_value = (line[1], line[2], line[3])
                            except IndexError:
                                pass
                            options_dictionary[key] = key_value

                        options_dictionary[key] = key_value
                    elif "--" not in line[0] :
                        # Sample key is the well
                        sample_key = line[0]
                        tmp_line.append(line[i])

                if sample_key:
                    self.sample_dictionary[sample_key] = tmp_line

        self.args = SimpleNamespace(**options_dictionary)

        self.args.UseTemperatureModule = self.to_bool(self.args.UseTemperatureModule)

        return self.sample_dictionary, self.args

    @staticmethod
    def to_bool(val: str) -> bool:
        # distutilis strtobool has been deprecated and removed from Python.
        return str(val).strip().lower() in ('y', 'yes', 't', 'true', 'on', '1')

